use std::path::PathBuf;

use clap::Parser;

use crate::config;

/// Multiomics — parallel multi-omics analysis: VCF + TSV + BED → HTML/JSON report.
///
/// Every input is optional; the report covers whatever is supplied.
#[derive(Parser, Debug, Clone)]
#[command(
    name = "multiomics",
    version,
    about = "Parallel multi-omics analysis: VCF + TSV + BED → integrated HTML/JSON report",
    long_about = None,
)]
pub struct Cli {
    // ── Primary inputs ────────────────────────────────────────────────────────
    /// VCF file for genomics variant analysis (all text inputs may be .gz)
    #[arg(long, value_name = "FILE")]
    pub genomics: Option<PathBuf>,

    /// VCF sample column to analyse (default: the tumor sample, else the first)
    #[arg(long, value_name = "NAME")]
    pub sample: Option<String>,

    /// Also use variants whose FILTER column is neither PASS nor "."
    #[arg(long, default_value_t = false)]
    pub include_filtered: bool,

    /// BED file with the target regions of an exome or panel: variants outside are
    /// left out, and the size of the regions is used for TMB
    #[arg(long, value_name = "FILE")]
    pub regions: Option<PathBuf>,

    /// PGS Catalog scoring file for a polygenic score; may be repeated
    #[arg(long, value_name = "FILE")]
    pub prs_scores: Vec<PathBuf>,

    /// Expression matrix TSV or raw-count matrix (genes × samples, first row = sample names)
    #[arg(long, value_name = "FILE")]
    pub transcriptomics: Option<PathBuf>,

    /// BED methylation file for epigenomics analysis (ENCODE bisulfite or 4-column format)
    #[arg(long, value_name = "FILE")]
    pub epigenomics: Option<PathBuf>,

    /// Age of the donor in years, compared with the epigenetic age
    #[arg(long, value_name = "YEARS")]
    pub chronological_age: Option<f64>,

    /// ATAC-seq peaks in ENCODE narrowPeak (BED6+4) format
    #[arg(long, value_name = "FILE")]
    pub atac: Option<PathBuf>,

    /// VCF with copy-number calls (CN, LOG2 or SVTYPE)
    #[arg(long, value_name = "FILE")]
    pub cnv: Option<PathBuf>,

    /// Optional FASTQ input for sequence-level QC
    #[arg(long, value_name = "FILE")]
    pub fastq: Option<PathBuf>,

    // ── Proteomics ────────────────────────────────────────────────────────────
    /// One or more mzML files for proteomics database search (requires --fasta).
    /// Pass multiple files to run a multi-file experiment-level search.
    #[arg(long, value_name = "FILE", num_args = 1..)]
    pub proteomics: Vec<PathBuf>,

    /// Directory containing *.mzML files (alternative to listing files individually)
    #[arg(long, value_name = "DIR")]
    pub proteomics_dir: Option<PathBuf>,

    /// Protein database FASTA for proteomics search
    #[arg(long, value_name = "FILE")]
    pub fasta: Option<PathBuf>,

    /// FDR threshold for proteomics reporting [default: 0.01]
    #[arg(long, default_value_t = 0.01f64)]
    pub proteomics_fdr: f64,

    /// Enable phosphoproteomics: variable +79.966 Da on S/T/Y (0 = disabled)
    #[arg(long, default_value_t = 0usize)]
    pub phospho_max_sites: usize,

    // ── Somatic variant calling ───────────────────────────────────────────────
    /// Tumor BAM for somatic variant calling (requires --normal-bam)
    #[arg(long, value_name = "FILE")]
    pub tumor_bam: Option<PathBuf>,

    /// Matched normal BAM for somatic variant calling
    #[arg(long, value_name = "FILE")]
    pub normal_bam: Option<PathBuf>,

    /// Minimum tumor log-odds score for somatic calls (default: 6.3)
    #[arg(long, default_value_t = 6.3)]
    pub somatic_min_lod: f64,

    // ── Reference genome ────────────────────────────────────────────
    /// Reference FASTA; enables 96-channel COSMIC signatures, microhomology-based
    /// HRD and reference-based MSI
    #[arg(long, value_name = "FILE")]
    pub reference: Option<PathBuf>,

    // ── Single-cell ───────────────────────────────────────────────────────────
    /// 10x Genomics MEX directory for single-cell analysis
    #[arg(long, value_name = "DIR")]
    pub scrna: Option<PathBuf>,

    /// Leiden resolution: higher values give more clusters
    #[arg(long, default_value_t = 1.0)]
    pub leiden_resolution: f64,

    /// Number of UMAP neighbors (default: 15)
    #[arg(long, default_value_t = 15usize)]
    pub umap_neighbors: usize,

    /// Leave predicted doublets (two cells in one droplet) out of the clustering
    #[arg(long, default_value_t = false)]
    pub remove_doublets: bool,

    /// Expected fraction of doublets (default: 0.008 per 1000 cells)
    #[arg(long, value_name = "FRACTION")]
    pub doublet_rate: Option<f64>,

    // ── Gene quantification ───────────────────────────────────────────────────
    /// BAM file for gene quantification (requires --gtf)
    #[arg(long, value_name = "FILE")]
    pub bam: Option<PathBuf>,

    /// GTF/GFF3 annotation for gene quantification
    #[arg(long, value_name = "FILE")]
    pub gtf: Option<PathBuf>,

    /// Strandedness of the library behind --bam
    #[arg(long, value_enum, default_value_t = Strand::Unstranded)]
    pub strandedness: Strand,

    // ── Comparison mode (tumor-vs-normal / treatment-vs-control) ─────────────
    /// Control/normal VCF to compare --genomics with
    #[arg(long, value_name = "FILE", requires = "genomics")]
    pub compare_genomics: Option<PathBuf>,

    /// Control/normal expression TSV to compare --transcriptomics with
    #[arg(long, value_name = "FILE", requires = "transcriptomics")]
    pub compare_transcriptomics: Option<PathBuf>,

    /// Control/normal methylation BED to compare --epigenomics with
    #[arg(long, value_name = "FILE", requires = "epigenomics")]
    pub compare_epigenomics: Option<PathBuf>,

    /// Control ATAC-seq narrowPeak to compare --atac with
    #[arg(long, value_name = "FILE", requires = "atac")]
    pub compare_atac: Option<PathBuf>,

    // ── Enrichment ────────────────────────────────────────────────────────────
    /// GMT gene sets (e.g. MSigDB) for enrichment and GSEA, besides the built-in ones
    #[arg(long, value_name = "FILE")]
    pub gmt: Option<PathBuf>,

    // ── Differential expression ───────────────────────────────────────────────
    /// Treat --transcriptomics as raw counts: DESeq2-style test, CPM summaries
    #[arg(long, default_value_t = false)]
    pub raw_counts: bool,

    /// Control samples (column names, comma-separated); default: first half
    #[arg(long, value_name = "NAMES", value_delimiter = ',', requires = "case_samples")]
    pub control_samples: Vec<String>,

    /// Case samples (column names, comma-separated); default: second half
    #[arg(long, value_name = "NAMES", value_delimiter = ',', requires = "control_samples")]
    pub case_samples: Vec<String>,

    // ── Config ────────────────────────────────────────────────────────────────
    /// TOML configuration file (thresholds, output settings, performance tuning)
    #[arg(long, value_name = "FILE")]
    pub config: Option<PathBuf>,

    /// Print default configuration as TOML and exit
    #[arg(long, default_value_t = false)]
    pub dump_config: bool,

    /// Pre-configured threshold set for common use cases (cancer, plant, rna-seq, wgbs, atac, clinical)
    #[arg(long, value_enum)]
    pub preset: Option<config::Preset>,

    /// List all available presets and exit
    #[arg(long, default_value_t = false)]
    pub list_presets: bool,

    // ── Output ────────────────────────────────────────────────────────────────
    /// Output directory (created if it does not exist)
    #[arg(long, value_name = "DIR", default_value = "./multiomics_out")]
    pub output: PathBuf,

    /// Effective genome size in Mb for TMB calculation.
    /// Default: 35 when the annotation looks like an exome, otherwise 2800 (WGS).
    #[arg(long, value_name = "MB")]
    pub tmb_genome_mb: Option<f64>,

    /// Number of parallel worker threads (default: all logical cores)
    #[arg(long, value_name = "N")]
    pub threads: Option<usize>,

    /// Skip cross-modality correlation and factor analysis
    #[arg(long, default_value_t = false)]
    pub no_ml: bool,

    /// Emit JSON output only — no TUI, no HTML report
    #[arg(long, default_value_t = false)]
    pub json: bool,

    /// Plain log output instead of the TUI (automatic without a terminal)
    #[arg(long, default_value_t = false)]
    pub no_tui: bool,

    // ── Skip flags — selectively disable modules ──────────────────────────────
    /// Skip genomics variant analysis even if --genomics is provided
    #[arg(long, default_value_t = false)]
    pub skip_genomics: bool,

    /// Skip transcriptomics analysis even if --transcriptomics is provided
    #[arg(long, default_value_t = false)]
    pub skip_transcriptomics: bool,

    /// Skip epigenomics methylation analysis even if --epigenomics is provided
    #[arg(long, default_value_t = false)]
    pub skip_epigenomics: bool,

    /// Skip proteomics database search even if --proteomics is provided
    #[arg(long, default_value_t = false)]
    pub skip_proteomics: bool,

    /// Skip single-cell RNA analysis even if --scrna is provided
    #[arg(long, default_value_t = false)]
    pub skip_scrna: bool,

    /// Skip UMAP embedding within scRNA analysis (clustering still runs)
    #[arg(long, default_value_t = false)]
    pub no_umap: bool,

    /// Disable GPU acceleration — use CPU for all compute (including UMAP)
    #[arg(long, default_value_t = false)]
    pub no_gpu: bool,
}

/// Strandedness of an RNA-seq library.
#[derive(Debug, Clone, Copy, PartialEq, Eq, clap::ValueEnum)]
pub enum Strand {
    Unstranded,
    /// Read 1 has the orientation of the gene
    Forward,
    /// Read 1 is antisense to the gene (dUTP, TruSeq Stranded)
    Reverse,
}

impl Cli {
    /// Reject flag combinations that would otherwise be ignored silently.
    pub fn validate(&self) -> anyhow::Result<()> {
        let has_mzml = !self.proteomics.is_empty() || self.proteomics_dir.is_some();
        for (a, b, name) in [
            (self.tumor_bam.is_some(), self.normal_bam.is_some(), "--tumor-bam and --normal-bam"),
            (self.bam.is_some(), self.gtf.is_some(), "--bam and --gtf"),
            (has_mzml, self.fasta.is_some(), "--proteomics (or --proteomics-dir) and --fasta"),
        ] {
            anyhow::ensure!(a == b, "{name} must be given together");
        }
        let any = self.input_files().next().is_some();
        anyhow::ensure!(any, "no input given: use e.g. --genomics, --transcriptomics or --epigenomics (see --help)");
        for (flag, path) in self.input_files() {
            anyhow::ensure!(path.exists(), "Input for {flag} not found: '{}'", path.display());
        }
        for (flag, path) in [("--reference", &self.reference), ("--gmt", &self.gmt), ("--regions", &self.regions)] {
            if let Some(p) = path {
                anyhow::ensure!(p.exists(), "Input for {flag} not found: '{}'", p.display());
            }
        }
        if self.genomics.is_none() {
            for (given, flag) in [
                (self.sample.is_some(), "--sample"),
                (!self.prs_scores.is_empty(), "--prs-scores"),
                (self.reference.is_some(), "--reference"),
                (self.regions.is_some(), "--regions"),
            ] {
                anyhow::ensure!(!given, "{flag} needs --genomics");
            }
        }
        anyhow::ensure!(
            self.chronological_age.is_none() || self.epigenomics.is_some(),
            "--chronological-age needs --epigenomics"
        );
        anyhow::ensure!(
            self.scrna.is_some() || (!self.remove_doublets && self.doublet_rate.is_none()),
            "--remove-doublets and --doublet-rate need --scrna"
        );
        anyhow::ensure!(
            self.doublet_rate.is_none_or(|r| r > 0.0 && r <= 0.5),
            "--doublet-rate must be above 0 and at most 0.5"
        );
        anyhow::ensure!(self.tmb_genome_mb.is_none_or(|mb| mb > 0.0), "--tmb-genome-mb must be positive");
        Ok(())
    }

    /// Files to analyse, with the flag each came from.
    fn input_files(&self) -> impl Iterator<Item = (&'static str, &PathBuf)> {
        [
            ("--genomics", &self.genomics),
            ("--transcriptomics", &self.transcriptomics),
            ("--epigenomics", &self.epigenomics),
            ("--atac", &self.atac),
            ("--cnv", &self.cnv),
            ("--fastq", &self.fastq),
            ("--tumor-bam", &self.tumor_bam),
            ("--normal-bam", &self.normal_bam),
            ("--scrna", &self.scrna),
            ("--bam", &self.bam),
            ("--gtf", &self.gtf),
            ("--proteomics-dir", &self.proteomics_dir),
            ("--compare-genomics", &self.compare_genomics),
            ("--compare-transcriptomics", &self.compare_transcriptomics),
            ("--compare-epigenomics", &self.compare_epigenomics),
            ("--compare-atac", &self.compare_atac),
        ]
        .into_iter()
        .filter_map(|(flag, path)| path.as_ref().map(|p| (flag, p)))
        .chain(self.proteomics.iter().map(|p| ("--proteomics", p)))
        .chain(self.prs_scores.iter().map(|p| ("--prs-scores", p)))
    }

    pub fn has_compare(&self) -> bool {
        self.compare_genomics.is_some()
            || self.compare_transcriptomics.is_some()
            || self.compare_epigenomics.is_some()
            || self.compare_atac.is_some()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn check(args: &str) -> anyhow::Result<()> {
        Cli::try_parse_from(std::iter::once("multiomics").chain(args.split_whitespace()))?.validate()
    }

    #[test]
    fn single_modalities_are_accepted_and_orphan_flags_rejected() {
        let f = concat!(env!("CARGO_MANIFEST_DIR"), "/Cargo.toml");
        for ok in ["--genomics F", "--transcriptomics F", "--epigenomics F", "--fastq F", "--bam F --gtf F"] {
            check(&ok.replace('F', f)).unwrap();
        }
        for bad in [
            "",
            "--genomics /nope.vcf",
            "--bam F",
            "--tumor-bam F",
            "--proteomics F",
            "--transcriptomics F --prs-scores F",
            "--transcriptomics F --control-samples a",
            "--compare-genomics F",
            "--transcriptomics F --regions F",
            "--genomics F --regions /nope.bed",
            "--genomics F --remove-doublets",
            "--scrna F --doublet-rate 8",
        ] {
            assert!(check(&bad.replace('F', f)).is_err(), "{bad}");
        }
    }
}
