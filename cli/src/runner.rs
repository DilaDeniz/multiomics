use std::path::Path;
use std::time::Instant;

use anyhow::{Context, Result};
use crossbeam_channel::{unbounded, Sender};
use rayon::ThreadPoolBuilder;

use biomics_core::ProgressEvent;
use epigenomics_core::{EpigenomicsOptions, EpigenomicsSummary};
use genomics_core::cancer::compute_tmb;
use genomics_core::reference::ref_concordance;
use genomics_core::{GenomicsOptions, GenomicsSummary, ScoringFile, VcfOptions};
use integration_layer::{run_integration_with, IntegrationOptions, IntegrationSummary, Modalities};
use transcriptomics_core::{
    significant_de, DeThresholds, Strandedness, TranscriptomicsOptions, TranscriptomicsSummary,
};

use crate::args::{Cli, Strand};
use crate::compare::run_comparison;
use crate::config::Config;
use crate::context_detect::{DetectedAssay, DetectedSpecies, SampleContext};
use crate::output::json::{
    write_cells, write_diff_expr, write_dmrs, write_gene_counts, write_json, write_psms, write_somatic_vcf,
};
use crate::output::write_html_report;
use crate::results::{Results, SomaticReport};
use crate::tui::app::{AppState, Phase, SharedState};

pub fn genomics_options(cli: &Cli, cfg: &Config) -> Result<GenomicsOptions> {
    let regions = cli.regions.as_deref().map(genomics_core::Regions::read).transpose()?;
    Ok(GenomicsOptions {
        regions: regions.map(std::sync::Arc::new),
        vcf: VcfOptions { sample: cli.sample.clone(), include_filtered: cli.include_filtered },
        high_impact_qual: cfg.genomics.high_impact_qual,
        min_af: cfg.genomics.min_af,
        max_high_impact: cfg.genomics.max_high_impact,
        chunk_size: cfg.performance.chunk_size,
    })
}

pub fn transcriptomics_options(cli: &Cli, cfg: &Config) -> TranscriptomicsOptions {
    let c = &cfg.transcriptomics;
    TranscriptomicsOptions {
        expressed_tpm: c.expressed_tpm,
        top_n_expressed: c.top_n_expressed,
        max_de_genes: c.max_de_genes,
        raw_counts: cli.raw_counts,
        groups: (!cli.case_samples.is_empty())
            .then(|| [cli.control_samples.clone(), cli.case_samples.clone()]),
        chunk_size: cfg.performance.chunk_size,
    }
}

pub fn epigenomics_options(cli: &Cli, cfg: &Config) -> EpigenomicsOptions {
    let c = &cfg.epigenomics;
    EpigenomicsOptions {
        hypermeth_threshold: c.hypermeth_threshold,
        hypometh_threshold: c.hypometh_threshold,
        cpg_island_min_len: c.cpg_island_min_len,
        cpg_island_min_cpoe: c.cpg_island_min_cpoe,
        chronological_age: cli.chronological_age,
        chunk_size: cfg.performance.chunk_size,
    }
}

#[cfg(feature = "atac")]
pub fn atac_options(cfg: &Config) -> atacseq_core::AtacOptions {
    atacseq_core::AtacOptions {
        min_signal: cfg.atac.min_signal,
        min_qvalue: cfg.atac.min_qvalue,
        top_n_peaks: cfg.atac.top_n_peaks,
        chunk_size: cfg.performance.chunk_size,
    }
}

pub fn de_thresholds(cfg: &Config) -> DeThresholds {
    DeThresholds {
        padj: cfg.transcriptomics.padj_threshold,
        log2fc: cfg.transcriptomics.log2fc_threshold,
        min_expression: cfg.transcriptomics.expressed_tpm,
    }
}

fn integration_options(cli: &Cli, cfg: &Config) -> IntegrationOptions {
    let i = &cfg.integration;
    IntegrationOptions {
        skip_ml: cli.no_ml,
        de: de_thresholds(cfg),
        titv_warn_below: cfg.genomics.titv_warn_below,
        titv_warn_above: cfg.genomics.titv_warn_above,
        global_meth_crit_below: cfg.epigenomics.global_meth_crit_below,
        global_meth_warn_below: cfg.epigenomics.global_meth_warn_below,
        hypermeth_threshold: cfg.epigenomics.hypermeth_threshold,
        hypometh_threshold: cfg.epigenomics.hypometh_threshold,
        correlation_insight_threshold: i.correlation_insight_threshold,
        min_pathway_overlap: i.min_pathway_overlap,
        top_n_pathways: i.top_n_pathways,
        gsea_n_permutations: i.gsea_n_permutations,
        gsea_min_size: i.gsea_min_size,
        gsea_max_size: i.gsea_max_size,
        gene_sets: Vec::new(),
    }
}

/// Handle to the TUI, a no-op without one.
#[derive(Clone)]
struct Display {
    state: Option<SharedState>,
    max_insights: usize,
}

impl Display {
    fn update(&self, f: impl FnOnce(&mut AppState)) {
        if let Some(mut s) = self.state.as_ref().and_then(|s| s.lock().ok()) {
            f(&mut s);
        }
    }

    fn insight(&self, level: &str, msg: impl AsRef<str>) {
        let msg = msg.as_ref();
        match level {
            "INFO" => log::info!("{msg}"),
            _ => log::warn!("{msg}"),
        }
        self.update(|s| s.push_insight(format!("[{level}] {msg}"), self.max_insights));
    }
}

/// Run every requested analysis and write the reports.
///
/// The VCF, expression and methylation files are analysed concurrently, and a
/// failure there aborts the run. Other modules are recorded in
/// [`Results::failures`] when they fail, so that the rest is still reported.
pub fn run_pipeline(
    cli: &Cli,
    cfg: &Config,
    state: Option<SharedState>,
    ctx: &SampleContext,
) -> Result<Results> {
    let start = Instant::now();
    let ui = Display { state, max_insights: cfg.output.max_tui_insights };
    if let Some(p) = &ctx.suggested_preset {
        if cli.preset.is_none() {
            ui.insight("INFO", format!("Consider --preset {}: {}", p.preset, p.reason));
        }
    }
    for w in &ctx.warnings {
        ui.insight("WARN", w);
    }

    let threads = match cli.threads {
        Some(n) if n > 0 => n,
        _ => std::thread::available_parallelism().map_or(4, |n| n.get()),
    };
    ThreadPoolBuilder::new()
        .num_threads(threads)
        .stack_size(cfg.performance.thread_stack_bytes)
        .build_global()
        .context("cannot start the worker threads")?;
    std::fs::create_dir_all(&cli.output)
        .with_context(|| format!("Cannot create output directory '{}'", cli.output.display()))?;

    let (genomics, transcriptomics, epigenomics) = run_primary(cli, cfg, &ui)?;
    let mut r = Results { genomics, transcriptomics, epigenomics, threads, ..Default::default() };

    if let Some(g) = &mut r.genomics {
        let failures = finish_genomics(g, cli, ctx);
        for f in &failures {
            ui.insight("WARN", f);
        }
        r.failures.extend(failures);
    }
    run_optional_modules(cli, cfg, &ui, &mut r);
    if cli.has_compare() {
        let mut failures = std::mem::take(&mut r.failures);
        r.comparison = attempt("Comparison", &ui, &mut failures, || run_comparison(cli, cfg, &r));
        r.failures = failures;
        if let Some(d) = r.comparison.as_ref().and_then(|c| c.epigenomics.as_ref()?.dmrs.as_ref()) {
            write_dmrs(&d.regions, &cli.output)?;
        }
        for i in r.comparison.iter().flat_map(|c| &c.insights) {
            ui.insight("INFO", i);
        }
    }
    // Only the analyses above need every single variant.
    if let Some(g) = &mut r.genomics {
        g.all_variants = Vec::new();
    }
    push_headlines(&r, cfg, &ui);

    ui.update(|s| s.phase = Phase::Integration);
    r.integration = integrate(cli, cfg, &ui, &mut r)?;
    ui.update(|s| s.integration_pct = 100.0);

    if let Some(de) = r.transcriptomics.as_ref().and_then(|t| t.diff_expr.as_ref()) {
        write_diff_expr(de, &cli.output)?;
    }
    r.elapsed_secs = start.elapsed().as_secs_f64();
    write_json(&r, cfg, ctx, &cli.output)?;
    if !cli.json {
        write_html_report(&r, cfg, ctx, &cli.output)?;
    }
    log::info!("Analysis complete in {:.1}s. Output: '{}'", r.elapsed_secs, cli.output.display());
    ui.update(|s| s.phase = Phase::Done);
    Ok(r)
}

type Primary = (Option<GenomicsSummary>, Option<TranscriptomicsSummary>, Option<EpigenomicsSummary>);

fn run_primary(cli: &Cli, cfg: &Config, ui: &Display) -> Result<Primary> {
    ui.update(|s| s.phase = Phase::Primary);
    let (vcf, tsv, bed) = (
        cli.genomics.as_deref().filter(|_| !cli.skip_genomics),
        cli.transcriptomics.as_deref().filter(|_| !cli.skip_transcriptomics),
        cli.epigenomics.as_deref().filter(|_| !cli.skip_epigenomics),
    );
    std::thread::scope(|s| {
        let g = s.spawn(|| {
            let run = |p: &Path, tx: &_| genomics_core::analyze_vcf_with(p, &genomics_options(cli, cfg)?, Some(tx));
            with_progress(vcf, ui, |s| &mut s.genomics, run)
        });
        let t = s.spawn(|| {
            let run = |p: &Path, tx: &_| {
                transcriptomics_core::analyze_tsv_with(p, &transcriptomics_options(cli, cfg), Some(tx))
            };
            with_progress(tsv, ui, |s| &mut s.transcriptomics, run)
        });
        let e = s.spawn(|| {
            let run =
                |p: &Path, tx: &_| epigenomics_core::analyze_bed_with(p, &epigenomics_options(cli, cfg), Some(tx));
            with_progress(bed, ui, |s| &mut s.epigenomics, run)
        });
        Ok((joined(g)?, joined(t)?, joined(e)?))
    })
}

/// Result of a scoped thread; a panic carries on in this thread.
fn joined<T>(h: std::thread::ScopedJoinHandle<'_, T>) -> T {
    h.join().unwrap_or_else(|p| std::panic::resume_unwind(p))
}

/// Analyse `path`, if any, while its progress is shown live.
fn with_progress<T>(
    path: Option<&Path>,
    ui: &Display,
    gauge: impl Fn(&mut AppState) -> &mut crate::tui::app::Gauge + Sync,
    run: impl FnOnce(&Path, &Sender<ProgressEvent>) -> Result<T>,
) -> Result<Option<T>> {
    let Some(path) = path else {
        ui.update(|s| gauge(s).skipped = true);
        return Ok(None);
    };
    let (tx, rx) = unbounded::<ProgressEvent>();
    std::thread::scope(|scope| {
        scope.spawn(|| {
            for ev in rx {
                ui.update(|s| {
                    let g = gauge(s);
                    g.pct = ev.fraction() * 100.0;
                    g.rps = ev.records_per_sec;
                });
            }
            ui.update(|s| gauge(s).pct = 100.0);
        });
        let result = run(path, &tx);
        drop(tx);
        result.with_context(|| format!("analysis of '{}' failed", path.display())).map(Some)
    })
}

/// TMB, reference-guided analyses and polygenic scores. Returns failures.
fn finish_genomics(g: &mut GenomicsSummary, cli: &Cli, ctx: &SampleContext) -> Vec<String> {
    let mut failures = Vec::new();

    // The coordinates of the chrX check are human.
    if matches!(ctx.species, DetectedSpecies::Mouse | DetectedSpecies::Plant) {
        if let Some(qc) = &mut g.sample_qc {
            qc.sex_chromosomes = None;
        }
    }

    let (genome_mb, source) = match (cli.tmb_genome_mb, g.target_bp, ctx.genomics_assay) {
        (Some(mb), ..) => (mb, "user-specified"),
        (None, Some(bp), _) => (bp as f64 / 1e6, "target regions"),
        (None, None, Some(DetectedAssay::WholeExomeSeq)) => (35.0, "WES (auto)"),
        (None, None, Some(DetectedAssay::WholeGenomeSeq)) => (2800.0, "WGS (auto)"),
        _ => (2800.0, "WGS (assumed; set --regions or --tmb-genome-mb for exomes and panels)"),
    };
    let tmb = compute_tmb(g.total_variants, genome_mb, source);
    let germline_like = tmb.is_germline_like();
    // The human genome size says nothing about other species.
    if ctx.species != DetectedSpecies::Plant || cli.tmb_genome_mb.is_some() || g.target_bp.is_some() {
        g.tmb = Some(tmb);
    }

    if let Some(path) = &cli.reference {
        match genomics_core::load_reference(path, &g.all_variants) {
            Ok(refs) => {
                let c = ref_concordance(&g.all_variants, &refs);
                if c.checked == 0 || c.fraction() < 0.95 {
                    failures.push(format!(
                        "Reference-guided analysis skipped: '{}' does not match the VCF ({} of {} REF \
                         alleles agree). Use the assembly the variants were called on.",
                        path.display(),
                        c.matched,
                        c.checked
                    ));
                } else {
                    let v = &g.all_variants;
                    g.hrd = Some(genomics_core::compute_hrd_score_with_reference(v, &refs));
                    g.msi = Some(genomics_core::compute_msi_with_reference(v, &refs, genome_mb, germline_like));
                    g.cosmic_signatures =
                        Some(genomics_core::cosmic::compute_mutational_signatures_with_context(v, &refs));
                }
            }
            Err(e) => failures.push(format!("Reference-guided analysis failed: {e:#}")),
        }
    }

    let mut scores = Vec::new();
    for path in &cli.prs_scores {
        match ScoringFile::read(path) {
            Ok(s) => match (&ctx.genome_build, canonical_build(&s.genome_build)) {
                (Some(vcf), Some(score)) if vcf != score => failures.push(format!(
                    "Polygenic score {} skipped: it uses {score} coordinates but the VCF is {vcf}",
                    s.pgs_id
                )),
                _ => scores.push(s),
            },
            Err(e) => failures.push(format!("{e:#}")),
        }
    }
    if let Some(vcf) = cli.genomics.as_ref().filter(|_| !scores.is_empty()) {
        match genomics_core::score_vcf(vcf, cli.sample.as_deref(), &scores) {
            Ok(r) => g.prs_scores = r,
            Err(e) => failures.push(format!("Polygenic scoring failed: {e:#}")),
        }
    }
    failures
}

fn canonical_build(name: &str) -> Option<&'static str> {
    let n = name.to_ascii_lowercase();
    if n.contains("38") {
        Some("GRCh38")
    } else if n.contains("37") || n.contains("hg19") {
        Some("GRCh37")
    } else {
        None
    }
}

/// Run one optional module; a failure is recorded instead of aborting.
fn attempt<T>(
    name: &str,
    ui: &Display,
    failures: &mut Vec<String>,
    f: impl FnOnce() -> Result<T>,
) -> Option<T> {
    log::info!("Running: {name}");
    match f() {
        Ok(v) => Some(v),
        Err(e) => {
            let msg = format!("{name} failed: {e:#}");
            ui.insight("WARN", &msg);
            failures.push(msg);
            None
        }
    }
}

fn run_optional_modules(cli: &Cli, cfg: &Config, ui: &Display, r: &mut Results) {
    ui.update(|s| s.phase = Phase::Modules);
    let failures = &mut r.failures;

    #[cfg(feature = "atac")]
    if let Some(path) = &cli.atac {
        r.atac = attempt("ATAC-seq analysis", ui, failures, || {
            atacseq_core::analyze_narrowpeak_with(path, &atac_options(cfg), None)
        });
    }
    #[cfg(not(feature = "atac"))]
    if cli.atac.is_some() {
        failures.push("--atac: this binary was built without the 'atac' feature".into());
    }

    #[cfg(feature = "cnv")]
    if let Some(path) = &cli.cnv {
        r.cnv = attempt("Copy-number analysis", ui, failures, || {
            let records = genomics_core::parse_cnv_vcf(path)?;
            anyhow::ensure!(!records.is_empty(), "no copy-number record in '{}'", path.display());
            Ok(genomics_core::summarize_cnv(&records, genomics_core::genome_size_from_header(path)?))
        });
    }
    #[cfg(not(feature = "cnv"))]
    if cli.cnv.is_some() {
        failures.push("--cnv: this binary was built without the 'cnv' feature".into());
    }

    if let (Some(tumor), Some(normal)) = (&cli.tumor_bam, &cli.normal_bam) {
        r.somatic = attempt("Somatic variant calling", ui, failures, || {
            let calls = genomics_core::call_somatic_from_bams(
                tumor,
                normal,
                13,
                20,
                cli.somatic_min_lod,
                2.2,
                0.1,
                8,
            )?;
            let summary = genomics_core::summarize_somatic(&calls);
            write_somatic_vcf(&calls, &cli.output)?;
            Ok(SomaticReport { summary, calls: calls.into_iter().filter(|c| c.pass).collect() })
        });
    }

    if let Some(dir) = cli.scrna.as_ref().filter(|_| !cli.skip_scrna) {
        let opts = scrna_core::ScrnaOptions {
            leiden_resolution: cli.leiden_resolution,
            umap_neighbors: (!cli.no_umap).then_some(cli.umap_neighbors),
            use_gpu: !cli.no_gpu,
            doublets: Some(scrna_core::DoubletOptions { expected_rate: cli.doublet_rate, ..Default::default() }),
            remove_doublets: cli.remove_doublets,
            ..Default::default()
        };
        r.scrna = attempt("Single-cell analysis", ui, failures, || {
            let s = scrna_core::run_scrna_pipeline_with(dir, &opts)?;
            write_cells(&s, &cli.output)?;
            Ok(s)
        });
    }

    if let (Some(bam), Some(gtf)) = (&cli.bam, &cli.gtf) {
        let strandedness = match cli.strandedness {
            Strand::Unstranded => Strandedness::Unstranded,
            Strand::Forward => Strandedness::Forward,
            Strand::Reverse => Strandedness::Reverse,
        };
        r.quant = attempt("Gene quantification", ui, failures, || {
            let (genes, counts) = transcriptomics_core::quantify(bam, gtf, strandedness, 10)?;
            write_gene_counts(&genes, &counts, &cli.output)?;
            Ok(transcriptomics_core::summarize_quant(&genes, &counts))
        });
    }

    if let Some(path) = &cli.fastq {
        r.fastq = attempt("FASTQ QC", ui, failures, || genomics_core::parse_fastq(path));
    }

    if let Some(fasta) = cli.fasta.as_ref().filter(|_| !cli.skip_proteomics) {
        r.proteomics = attempt("Proteomics search", ui, failures, || {
            let mut paths = cli.proteomics.clone();
            if let Some(dir) = &cli.proteomics_dir {
                paths.extend(mzml_files(dir)?);
            }
            let spectra: Vec<Vec<u8>> = paths
                .iter()
                .map(|p| std::fs::read(p).with_context(|| format!("reading '{}'", p.display())))
                .collect::<Result<_>>()?;
            let slices: Vec<&[u8]> = spectra.iter().map(Vec::as_slice).collect();
            let fasta = biomics_core::open_input(fasta)?;
            let p = proteomics_core::run_proteomics_multi(
                &slices,
                &fasta,
                cli.proteomics_fdr,
                cli.phospho_max_sites,
            )?;
            write_psms(&p.psms, &cli.output)?;
            Ok(p)
        });
    }
}

fn integrate(cli: &Cli, cfg: &Config, ui: &Display, r: &mut Results) -> Result<IntegrationSummary> {
    let mut opts = integration_options(cli, cfg);
    if let Some(path) = &cli.gmt {
        let sets = attempt("GMT gene sets", ui, &mut r.failures, || integration_layer::parse_gmt(path));
        opts.gene_sets = sets.unwrap_or_default();
    }
    let modalities = Modalities {
        genomics: r.genomics.as_ref(),
        transcriptomics: r.transcriptomics.as_ref(),
        epigenomics: r.epigenomics.as_ref(),
    };
    let summary = run_integration_with(modalities, &opts)?;
    // Reversed, because the display lists the newest message first.
    for i in summary.insights.iter().take(5).rev() {
        ui.insight(i.level.as_str(), &i.message);
    }
    Ok(summary)
}

fn push_headlines(r: &Results, cfg: &Config, ui: &Display) {
    if let Some(g) = &r.genomics {
        ui.insight("INFO", format!("Genomics: {} variants, Ti/Tv {:.2}", g.total_variants, g.titv_ratio));
    }
    if let Some(t) = &r.transcriptomics {
        let de = t.diff_expr.as_deref().map_or(0, |de| significant_de(de, &de_thresholds(cfg)).len());
        ui.insight(
            "INFO",
            format!("Transcriptomics: {}/{} genes expressed, {de} differential", t.expressed_genes, t.total_genes),
        );
    }
    if let Some(e) = &r.epigenomics {
        ui.insight(
            "INFO",
            format!("Epigenomics: {:.1}% methylation at {} sites", e.global_methylation_pct, e.total_sites),
        );
    }
    #[cfg(feature = "atac")]
    if let Some(a) = &r.atac {
        ui.insight("INFO", format!("ATAC-seq: {} peaks", a.total_peaks));
    }
    if let Some(c) = &r.cnv {
        ui.insight(
            "INFO",
            format!("CNV: {} segments, ploidy {:.2}", c.total_segments, c.estimated_ploidy),
        );
    }
    if let Some(s) = &r.somatic {
        ui.insight("INFO", format!("Somatic calling: {} calls pass", s.summary.pass_count));
    }
    if let Some(q) = &r.quant {
        ui.insight(
            "INFO",
            format!("Quantification: {:.1}% of reads assigned to genes", q.assignment_rate * 100.0),
        );
    }
    if let Some(f) = &r.fastq {
        ui.insight("INFO", format!("FASTQ: {} reads, {:.1}% Q30", f.total_reads, f.q30_pct));
    }
    if let Some(s) = &r.scrna {
        ui.insight("INFO", format!("Single cell: {} cells in {} clusters", s.n_cells_after_qc, s.n_clusters));
    }
    if let Some(p) = &r.proteomics {
        ui.insight("INFO", format!("Proteomics: {} proteins from {} PSMs", p.n_proteins_1pct, p.n_psms_1pct));
    }
}

/// All `*.mzML` files of a directory, sorted by name.
fn mzml_files(dir: &Path) -> Result<Vec<std::path::PathBuf>> {
    let mut paths = Vec::new();
    for entry in std::fs::read_dir(dir).with_context(|| format!("reading '{}'", dir.display()))? {
        let path = entry?.path();
        if path.extension().is_some_and(|e| e.eq_ignore_ascii_case("mzml")) {
            paths.push(path);
        }
    }
    anyhow::ensure!(!paths.is_empty(), "no mzML file in '{}'", dir.display());
    paths.sort();
    Ok(paths)
}
