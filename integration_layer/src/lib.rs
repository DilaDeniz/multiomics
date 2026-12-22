//! Cross-modality integration: gene-level correlation, joint factors, pathway
//! enrichment, regulatory states and plain-English findings.

pub mod correlation;
pub mod gene_state;
pub mod gmt;
pub mod gsea;
pub mod immune;
pub mod insights;
pub mod mofa;
pub mod paradox;
pub mod pathway;
#[cfg(test)]
mod testutil;

pub use correlation::ModalityCorrelation;
pub use gene_state::{classify_gene_states, GeneRegulatoryProfile, GeneState};
pub use gmt::{gmt_enrichment_analysis, parse_gmt, GmtPathway};
pub use gsea::{gsea_preranked, GseaResult};
pub use insights::{derive_insights, Insight, InsightLevel, InsightModality};
pub use mofa::{run_mofa, MofaConfig, MofaResult, MofaSummary};
pub use paradox::{detect_paradoxes, GeneParadox, ParadoxEvidence, ParadoxKind};
pub use pathway::{
    canonical_symbol, enrichment_analysis, over_representation, EnrichmentResult, KeggPathway,
    KEGG_PATHWAYS,
};

use std::collections::BTreeMap;

use anyhow::Result;
use serde::{Deserialize, Serialize};

use epigenomics_core::EpigenomicsSummary;
use genomics_core::GenomicsSummary;
use transcriptomics_core::{
    significant_de_genes, DeThresholds, DiffExprResult, SamplePca, TranscriptomicsSummary,
};

/// Gene profiles kept in the summary; the state counts cover all genes.
const MAX_GENE_STATES: usize = 500;

/// Paradoxical genes kept in the summary, highest priority first.
const MAX_PARADOXES: usize = 500;

/// The modalities that were analysed. `None` means "not supplied", which is
/// different from a supplied file without data.
#[derive(Clone, Copy, Default)]
pub struct Modalities<'a> {
    pub genomics: Option<&'a GenomicsSummary>,
    pub transcriptomics: Option<&'a TranscriptomicsSummary>,
    pub epigenomics: Option<&'a EpigenomicsSummary>,
}

/// Run-time settings for the integration layer.
#[derive(Debug, Clone)]
pub struct IntegrationOptions {
    /// Skip correlation and factor analysis.
    pub skip_ml: bool,
    pub de: DeThresholds,
    pub titv_warn_below: f64,
    pub titv_warn_above: f64,
    pub global_meth_crit_below: f64,
    pub global_meth_warn_below: f64,
    pub hypermeth_threshold: f64,
    pub hypometh_threshold: f64,
    /// |ρ| at which a correlation becomes a finding.
    pub correlation_insight_threshold: f64,
    pub min_pathway_overlap: usize,
    pub top_n_pathways: usize,
    pub gsea_n_permutations: usize,
    pub gsea_min_size: usize,
    pub gsea_max_size: usize,
    /// User-supplied gene sets, tested besides the built-in ones.
    pub gene_sets: Vec<GmtPathway>,
}

impl Default for IntegrationOptions {
    fn default() -> Self {
        Self {
            skip_ml: false,
            de: DeThresholds::default(),
            titv_warn_below: 1.8,
            titv_warn_above: 3.0,
            global_meth_crit_below: 40.0,
            global_meth_warn_below: 55.0,
            hypermeth_threshold: 80.0,
            hypometh_threshold: 20.0,
            correlation_insight_threshold: 0.7,
            min_pathway_overlap: 2,
            top_n_pathways: 20,
            gsea_n_permutations: 1000,
            gsea_min_size: 10,
            gsea_max_size: 500,
            gene_sets: Vec::new(),
        }
    }
}

/// All cross-modality analysis results.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct IntegrationSummary {
    /// Spearman correlations ordered genomics, transcriptomics, epigenomics.
    /// `None` marks a pair without enough shared genes.
    pub correlation_matrix: Vec<Vec<Option<f64>>>,
    /// The same correlations with p-values and the number of genes behind them.
    #[serde(default)]
    pub correlations: Vec<ModalityCorrelation>,
    /// Sample-level PCA of the expression matrix (three or more samples).
    pub pca: Option<SamplePca>,
    /// Joint factor analysis with genes as observations.
    pub mofa: Option<MofaSummary>,
    /// Over-representation of variant and DE genes in the built-in pathways.
    pub top_pathways: Vec<EnrichmentResult>,
    /// The same test against user-supplied gene sets.
    #[serde(default)]
    pub custom_pathways: Vec<EnrichmentResult>,
    /// Pre-ranked GSEA of the differential expression results.
    #[serde(default)]
    pub gsea: Vec<GseaResult>,
    /// Plain-English biological insights.
    pub insights: Vec<Insight>,
    /// Genes with contradictory or converging signals.
    pub paradoxes: Vec<GeneParadox>,
    /// Per-gene regulatory states, the most notable genes first.
    pub gene_states: Vec<GeneRegulatoryProfile>,
    /// Number of genes in each state, over all genes.
    #[serde(default)]
    pub gene_state_counts: BTreeMap<String, usize>,
    /// Tumor purity from allele fractions, cross-checked with methylation.
    #[serde(default)]
    pub tumor_purity: Option<genomics_core::cancer::TumorPurityResult>,
    /// Horvath epigenetic age clock result (cloned from epigenomics summary).
    #[serde(default)]
    pub methylation_age: Option<epigenomics_core::clock::MethylationAgeResult>,
    /// Tumor mutational burden result (cloned from genomics summary).
    #[serde(default)]
    pub tmb: Option<genomics_core::cancer::TmbResult>,
    /// Microsatellite instability result (cloned from genomics summary).
    #[serde(default)]
    pub msi: Option<genomics_core::cancer::MsiResult>,
    /// Immune evasion score derived from checkpoint gene expression.
    #[serde(default)]
    pub immune_evasion: Option<immune::ImmuneEvasionScore>,
}

/// Integrate three modalities with default settings.
pub fn run_integration(
    genomics: &GenomicsSummary,
    transcr: &TranscriptomicsSummary,
    epigen: &EpigenomicsSummary,
    skip_ml: bool,
) -> Result<IntegrationSummary> {
    let modalities = Modalities {
        genomics: Some(genomics),
        transcriptomics: Some(transcr),
        epigenomics: Some(epigen),
    };
    run_integration_with(modalities, &IntegrationOptions { skip_ml, ..Default::default() })
}

/// Integrate whatever modalities are available.
pub fn run_integration_with(m: Modalities, opts: &IntegrationOptions) -> Result<IntegrationSummary> {
    let (top_pathways, custom_pathways) = pathway_enrichment(&m, opts);
    let gsea = m
        .transcriptomics
        .and_then(|t| t.diff_expr.as_deref())
        .map(|de| gsea_of_de(de, opts))
        .unwrap_or_default();

    let (correlations, mofa) = if opts.skip_ml {
        (Vec::new(), None)
    } else {
        (correlation::correlate_modalities(&m), joint_factors(&m))
    };

    let mut insights = derive_insights(&m, opts, &correlations, &top_pathways);

    let mut paradoxes = detect_paradoxes(&m, &opts.de);
    log::info!("Multi-modal paradox detection: {} paradoxes found", paradoxes.len());
    if !paradoxes.is_empty() {
        insights.push(Insight::info(
            InsightModality::Integration,
            format!("{} multi-modal paradoxes detected — see report for details", paradoxes.len()),
        ));
    }

    let mut gene_states = classify_gene_states(&m, &paradoxes, &opts.de);
    let mut gene_state_counts = BTreeMap::new();
    for g in &gene_states {
        *gene_state_counts.entry(g.state.as_str().to_string()).or_insert(0) += 1;
    }
    let silenced_with_variants =
        gene_states.iter().filter(|g| g.state == GeneState::Silenced && g.has_variant).count();
    if silenced_with_variants >= 2 {
        insights.push(Insight::warn(
            InsightModality::Integration,
            format!(
                "{silenced_with_variants} genes silenced with high-impact variants — possible \
                 tumor suppressor candidates"
            ),
        ));
    }
    gene_states.truncate(MAX_GENE_STATES);
    paradoxes.truncate(MAX_PARADOXES);

    let tumor_purity = tumor_purity(&m);
    let immune_evasion = m.transcriptomics.and_then(immune::compute_immune_evasion);
    biomarker_insights(&m, tumor_purity.as_ref(), immune_evasion.as_ref(), &mut insights);
    if let Some(top) = gsea.iter().filter(|r| r.padj < 0.05).min_by(|a, b| a.padj.total_cmp(&b.padj)) {
        insights.push(Insight::info(
            InsightModality::Transcriptomics,
            format!(
                "GSEA: '{}' is the most significantly {} gene set (NES = {:.2}, padj = {:.2e}).",
                top.pathway_name,
                if top.es > 0.0 { "up-regulated" } else { "down-regulated" },
                top.nes,
                top.padj
            ),
        ));
    }

    // Most severe first; the order of the rules breaks ties.
    insights.sort_by_key(|i| match i.level {
        InsightLevel::Critical => 0,
        InsightLevel::Warning => 1,
        InsightLevel::Info => 2,
    });

    Ok(IntegrationSummary {
        correlation_matrix: correlation::correlation_matrix(&correlations),
        correlations,
        pca: m.transcriptomics.and_then(|t| t.sample_pca.clone()),
        mofa,
        top_pathways,
        custom_pathways,
        gsea,
        insights,
        paradoxes,
        gene_states,
        gene_state_counts,
        tumor_purity,
        methylation_age: m.epigenomics.and_then(|e| e.methylation_age.clone()),
        tmb: m.genomics.and_then(|g| g.tmb.clone()),
        msi: m.genomics.and_then(|g| g.msi.clone()),
        immune_evasion,
    })
}

/// Over-representation of high-impact variant genes and DE genes.
fn pathway_enrichment(
    m: &Modalities,
    opts: &IntegrationOptions,
) -> (Vec<EnrichmentResult>, Vec<EnrichmentResult>) {
    let variant_genes = m.genomics.map(|g| g.high_impact_genes.as_slice()).unwrap_or_default();
    let mut query = variant_genes.to_vec();
    if let Some(de) = m.transcriptomics.and_then(|t| t.diff_expr.as_ref()) {
        query.extend(significant_de_genes(de, &opts.de));
    }
    query.sort_unstable();
    query.dedup();
    if query.is_empty() {
        return Default::default();
    }

    // DE genes can only come from the measured genes; variants from any gene.
    let measured: Option<Vec<String>> = match m.transcriptomics {
        Some(t) if variant_genes.is_empty() => Some(t.gene_stats.keys().cloned().collect()),
        _ => None,
    };
    let top = |mut r: Vec<EnrichmentResult>| {
        r.truncate(opts.top_n_pathways);
        r
    };
    (
        top(enrichment_analysis(&query, opts.min_pathway_overlap, measured.as_deref())),
        top(gmt_enrichment_analysis(
            &query,
            &opts.gene_sets,
            opts.min_pathway_overlap,
            measured.as_deref(),
        )),
    )
}

/// GSEA on all tested genes, ranked by signed significance.
fn gsea_of_de(de: &[DiffExprResult], opts: &IntegrationOptions) -> Vec<GseaResult> {
    let tested = de.iter().any(|r| r.p_value.is_finite());
    let ranked: Vec<(String, f64)> = de
        .iter()
        .map(|r| {
            let metric = if tested {
                // p = 0 is an underflow, not infinite evidence.
                -r.p_value.max(f64::MIN_POSITIVE).log10() * r.log2_fold_change.signum()
            } else {
                r.log2_fold_change
            };
            (r.gene_id.clone(), if r.p_value.is_nan() && tested { f64::NAN } else { metric })
        })
        .collect();
    let run = |ranked: &[(String, f64)], sets: &[(&str, &str, &[&str])]| {
        gsea_preranked(ranked, sets, opts.gsea_min_size, opts.gsea_max_size, opts.gsea_n_permutations)
    };

    let canonical: Vec<(String, f64)> =
        ranked.iter().map(|(g, m)| (canonical_symbol(g), *m)).collect();
    let built_in: Vec<(&str, &str, &[&str])> =
        KEGG_PATHWAYS.iter().map(|p| (p.id, p.name, p.genes)).collect();
    let mut results = run(&canonical, &built_in);

    let genes: Vec<Vec<&str>> =
        opts.gene_sets.iter().map(|s| s.genes.iter().map(String::as_str).collect()).collect();
    let custom: Vec<(&str, &str, &[&str])> = opts
        .gene_sets
        .iter()
        .zip(&genes)
        .map(|(s, g)| (s.name.as_str(), s.name.as_str(), g.as_slice()))
        .collect();
    results.extend(run(&ranked, &custom));

    results.sort_by(|a, b| a.padj.total_cmp(&b.padj).then_with(|| b.nes.abs().total_cmp(&a.nes.abs())));
    results.truncate(opts.top_n_pathways);
    for r in &mut results {
        r.running_sum = Vec::new(); // one value per gene: too bulky for a report
    }
    results
}

/// MOFA with genes as observations and one view per modality.
fn joint_factors(m: &Modalities) -> Option<MofaSummary> {
    let (genes, views) = correlation::gene_views(m)?;
    let input: Vec<(&str, &ndarray::Array2<f64>)> =
        views.iter().map(|v| (v.name, &v.data)).collect();
    let n_features: usize = views.iter().map(|v| v.features.len()).sum();
    let cfg = MofaConfig {
        n_factors: 3.min(n_features),
        max_iter: 500,
        tol: 1e-6,
        ..Default::default()
    };
    match run_mofa(&input, &cfg) {
        Ok(r) => Some(MofaSummary::new(&genes, &views, r)),
        Err(e) => {
            log::warn!("Joint factor analysis failed: {e:#}");
            None
        }
    }
}

fn tumor_purity(m: &Modalities) -> Option<genomics_core::cancer::TumorPurityResult> {
    let g = m.genomics?;
    // The VAF model assumes somatic calls. Germline heterozygotes also peak at
    // 0.5 and would make any normal sample look like a pure tumor.
    if g.tmb.as_ref().is_some_and(|t| t.is_germline_like()) {
        return None;
    }
    let methylation = m.epigenomics.map_or(0.0, |e| e.global_methylation_pct);
    Some(genomics_core::cancer::estimate_tumor_purity(&g.high_impact, methylation))
}

fn biomarker_insights(
    m: &Modalities,
    purity: Option<&genomics_core::cancer::TumorPurityResult>,
    immune: Option<&immune::ImmuneEvasionScore>,
    out: &mut Vec<Insight>,
) {
    use InsightModality::{Epigenomics, Genomics, Integration, Transcriptomics};

    if let Some(p) = purity {
        if let Some(c) = p.consensus_purity.filter(|c| *c > 0.7) {
            out.push(Insight::info(
                Integration,
                format!("High tumor purity estimated: {:.0}% (VAF-based)", c * 100.0),
            ));
        }
        if let (true, Some(v), Some(meth)) = (p.discordant, p.vaf_purity, p.methylation_purity) {
            out.push(Insight::warn(
                Integration,
                format!(
                    "Purity estimates discordant between VAF ({:.0}%) and methylation ({:.0}%) — \
                     possible tumor heterogeneity",
                    v * 100.0,
                    meth * 100.0
                ),
            ));
        }
    }

    if let Some(g) = m.genomics {
        if !g.kataegis_loci.is_empty() {
            out.push(Insight::warn(
                Genomics,
                format!(
                    "{} kataegis loci detected — clustered mutations as left by APOBEC/AID activity",
                    g.kataegis_loci.len()
                ),
            ));
        }
        if g.hrd.as_ref().is_some_and(|h| h.hrd_class == "HRD-HIGH") {
            out.push(Insight::warn(
                Genomics,
                "HRD-HIGH indel pattern: compatible with a homologous-recombination defect such as \
                 BRCA1/2 loss; confirm with a validated assay",
            ));
        }
        let tmb = g.tmb.as_ref().filter(|t| t.tmb_class == "TMB-H");
        let msi = g.msi.as_ref().filter(|s| s.msi_class == "MSI-H");
        match (tmb, msi) {
            (Some(t), Some(_)) => out.push(Insight::warn(
                Genomics,
                format!(
                    "TMB-H ({:.1} mutations per Mb) with an MSI-H pattern: typical of mismatch \
                     repair deficiency; confirm with a validated assay",
                    t.tmb
                ),
            )),
            (Some(t), None) => out.push(Insight::warn(
                Genomics,
                format!(
                    "TMB-H: {:.1} mutations per Mb (cutoff 10). Only meaningful for somatic calls.",
                    t.tmb
                ),
            )),
            (None, Some(s)) => out.push(Insight::warn(
                Genomics,
                format!(
                    "MSI-H pattern (score = {:.2}) — suggests mismatch repair deficiency; confirm \
                     with MSI-PCR or MMR immunohistochemistry",
                    s.msi_score
                ),
            )),
            (None, None) => {}
        }
    }

    if let Some(age) = m.epigenomics.and_then(|e| e.methylation_age.as_ref()) {
        out.push(Insight::info(
            Epigenomics,
            format!(
                "Epigenetic age: {:.1} years (coverage: {}/{} clock CpGs)",
                age.biological_age, age.cpgs_found, age.cpgs_total
            ),
        ));
        if let (Some(true), Some(delta)) = (age.age_accelerated, age.age_delta) {
            out.push(Insight::warn(
                Epigenomics,
                format!("Epigenetic age acceleration detected (+{delta:.1} years)"),
            ));
        }
    }

    if immune.is_some_and(|i| i.evasion_class == "HIGH") {
        out.push(Insight::warn(
            Transcriptomics,
            "HIGH immune evasion score — checkpoint genes are strongly expressed relative to \
             antigen presentation",
        ));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testutil::*;

    #[test]
    fn a_missing_modality_produces_no_findings_about_it() {
        let g = genomics(&["TP53", "KRAS"]);
        let m = Modalities { genomics: Some(&g), ..Default::default() };
        let s = run_integration_with(m, &Default::default()).unwrap();
        assert!(s.insights.iter().any(|i| i.modality == InsightModality::Genomics));
        assert!(!s.insights.iter().any(|i| {
            matches!(i.modality, InsightModality::Transcriptomics | InsightModality::Epigenomics)
        }));
        assert!(s.pca.is_none() && s.mofa.is_none() && s.correlations.is_empty());
        assert_eq!(s.correlation_matrix[0][1], None);
    }

    #[test]
    fn messages_do_not_repeat_the_level() {
        let g = genomics(&["TP53", "KRAS", "TP53"]);
        let t = transcriptomics((0..30).map(|i| (format!("G{i}"), i as f64)).chain([("TP53".into(), 0.1), ("KRAS".into(), 0.1)]));
        let e = epigenomics((0..30).map(|i| (format!("G{i}"), 3.0 * i as f64)));
        let s = run_integration(&g, &t, &e, false).unwrap();
        assert!(!s.insights.is_empty());
        assert!(s.insights.iter().all(|i| !i.message.starts_with('[')), "{:?}", s.insights);
        let mofa = s.mofa.unwrap();
        assert_eq!((mofa.n_genes, mofa.views.len()), (30, 2));
    }

    #[test]
    fn summary_survives_a_json_round_trip() {
        let mut t = transcriptomics((0..40).map(|i| (format!("G{i}"), i as f64)));
        t.diff_expr = Some((0..40).map(|i| de(&format!("G{i}"), i as f64 - 20.0, f64::NAN)).collect());
        let sets = vec![GmtPathway {
            name: "UP".into(),
            description: String::new(),
            genes: (28..40).map(|i| format!("G{i}")).collect(),
        }];
        let opts = IntegrationOptions { gene_sets: sets, ..Default::default() };
        let s = run_integration_with(Modalities { transcriptomics: Some(&t), ..Default::default() }, &opts).unwrap();
        assert_eq!(s.gsea[0].pathway_id, "UP");
        assert!(s.gsea[0].es > 0.9 && s.gsea[0].padj < 1e-4);
        assert_eq!(s.custom_pathways[0].overlap, 12);
        let back: IntegrationSummary = serde_json::from_str(&serde_json::to_string(&s).unwrap()).unwrap();
        assert_eq!(back.gsea.len(), s.gsea.len());
    }

    #[test]
    fn germline_calls_do_not_get_a_tumor_purity() {
        let mut g = genomics(&["A"]);
        for v in &mut g.high_impact {
            v.af = Some(0.5);
        }
        g.tmb = Some(genomics_core::cancer::compute_tmb(4_000_000, 2800.0, "WGS"));
        let m = Modalities { genomics: Some(&g), ..Default::default() };
        assert!(run_integration_with(m, &Default::default()).unwrap().tumor_purity.is_none());
    }
}
