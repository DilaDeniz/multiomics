use serde::{Deserialize, Serialize};

use epigenomics_core::EpigenomicsSummary;
use genomics_core::GenomicsSummary;
use transcriptomics_core::{significant_de, TranscriptomicsSummary};

use crate::correlation::ModalityCorrelation;
use crate::pathway::EnrichmentResult;
use crate::{IntegrationOptions, Modalities};

/// Severity level of a discovered insight.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum InsightLevel {
    Info,
    Warning,
    Critical,
}

impl InsightLevel {
    pub fn as_str(self) -> &'static str {
        match self {
            InsightLevel::Info => "INFO",
            InsightLevel::Warning => "WARN",
            InsightLevel::Critical => "CRIT",
        }
    }

    pub fn color_hex(self) -> &'static str {
        match self {
            InsightLevel::Info => "#28a745",
            InsightLevel::Warning => "#ffc107",
            InsightLevel::Critical => "#dc3545",
        }
    }
}

/// Which modality generated this insight.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum InsightModality {
    Genomics,
    Transcriptomics,
    Epigenomics,
    Integration,
}

impl InsightModality {
    pub fn as_str(self) -> &'static str {
        match self {
            InsightModality::Genomics => "Genomics",
            InsightModality::Transcriptomics => "Transcriptomics",
            InsightModality::Epigenomics => "Epigenomics",
            InsightModality::Integration => "Integration",
        }
    }
}

/// A plain-English biological finding produced by the insight engine.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Insight {
    pub level: InsightLevel,
    pub modality: InsightModality,
    pub message: String,
}

impl Insight {
    pub(crate) fn info(modality: InsightModality, message: impl Into<String>) -> Self {
        Self {
            level: InsightLevel::Info,
            modality,
            message: message.into(),
        }
    }

    pub(crate) fn warn(modality: InsightModality, message: impl Into<String>) -> Self {
        Self {
            level: InsightLevel::Warning,
            modality,
            message: message.into(),
        }
    }

    pub(crate) fn crit(modality: InsightModality, message: impl Into<String>) -> Self {
        Self {
            level: InsightLevel::Critical,
            modality,
            message: message.into(),
        }
    }
}

/// Derive plain-English biological insights from the combined analysis results.
///
/// Modalities that were not supplied produce no findings.
pub fn derive_insights(
    m: &Modalities,
    opts: &IntegrationOptions,
    correlations: &[ModalityCorrelation],
    enrichment: &[EnrichmentResult],
) -> Vec<Insight> {
    let mut insights = Vec::new();

    if let Some(genomics) = m.genomics {
        check_titv_ratio(genomics, opts, &mut insights);
        check_variant_load(genomics, &mut insights);
        check_high_impact_genes(genomics, &mut insights);
        check_indel_burden(genomics, &mut insights);
    }
    if let Some(transcr) = m.transcriptomics {
        check_expression_breadth(transcr, &mut insights);
        check_differential_expression(transcr, opts, &mut insights);
        check_gene_identifiers(transcr, &mut insights);
    }
    if let Some(epigen) = m.epigenomics {
        check_global_methylation(epigen, opts, &mut insights);
        check_cpg_islands(epigen, &mut insights);
        check_extreme_methylation(epigen, opts, &mut insights);
    }

    check_cross_modality_correlation(correlations, opts, &mut insights);
    check_pathway_enrichment(enrichment, &mut insights);
    if let (Some(genomics), Some(transcr)) = (m.genomics, m.transcriptomics) {
        check_silencing_signature(genomics, transcr, m.epigenomics, &mut insights);
    }
    insights
}

fn check_titv_ratio(g: &GenomicsSummary, opts: &IntegrationOptions, out: &mut Vec<Insight>) {
    // The ratio of a handful of SNVs is noise.
    if g.snp_count < 100 || g.titv_ratio <= 0.0 {
        return;
    }
    let r = g.titv_ratio;
    if r < opts.titv_warn_below {
        out.push(Insight::warn(
            InsightModality::Genomics,
            format!(
                "Ti/Tv ratio of {r:.2} is below {:.1}; about 2.0–2.1 is expected for whole genomes \
                 and 2.8–3.0 for exomes. Possible sequencing artifact, FFPE damage, or enrichment bias.",
                opts.titv_warn_below
            ),
        ));
    } else if r > opts.titv_warn_above {
        out.push(Insight::warn(
            InsightModality::Genomics,
            format!(
                "Ti/Tv ratio of {r:.2} is above {:.1}. This may indicate hypermutation or a \
                 CpG-driven mutational signature.",
                opts.titv_warn_above
            ),
        ));
    }
}

fn check_variant_load(g: &GenomicsSummary, out: &mut Vec<Insight>) {
    if g.total_variants == 0 {
        out.push(Insight::warn(
            InsightModality::Genomics,
            if g.n_filtered > 0 {
                format!("No variant passed FILTER ({} records were excluded).", g.n_filtered)
            } else {
                "No variants detected. Check that the VCF file is correctly formatted and non-empty."
                    .to_string()
            },
        ));
    } else if g.total_variants > 5_000_000 {
        out.push(Insight::warn(
            InsightModality::Genomics,
            format!(
                "High variant load: {} variants detected. Typical WGS yields 3–4 M SNPs.",
                g.total_variants
            ),
        ));
    } else {
        out.push(Insight::info(
            InsightModality::Genomics,
            format!(
                "{} variants detected ({} SNPs, {} indels, Ti/Tv = {:.2}).",
                g.total_variants, g.snp_count, g.indel_count, g.titv_ratio
            ),
        ));
    }
}

fn check_high_impact_genes(g: &GenomicsSummary, out: &mut Vec<Insight>) {
    const DRIVERS: [&str; 10] =
        ["TP53", "KRAS", "BRCA1", "BRCA2", "APC", "PTEN", "RB1", "VHL", "MLH1", "MSH2"];
    if g.high_impact.is_empty() {
        return;
    }

    // Only annotated VCFs say whether a variant changes the protein.
    let altered: Vec<&str> = DRIVERS
        .into_iter()
        .filter(|d| g.high_impact.iter().any(|v| v.impact.is_some() && v.gene.as_deref() == Some(*d)))
        .collect();
    let unknown: Vec<&str> = DRIVERS
        .into_iter()
        .filter(|d| !altered.contains(d) && g.high_impact_genes.iter().any(|x| x == d))
        .collect();

    if !altered.is_empty() {
        out.push(Insight::crit(
            InsightModality::Genomics,
            format!(
                "Protein-altering variants in cancer driver genes: {}. These may be pathogenic. \
                 Manual review recommended.",
                altered.join(", ")
            ),
        ));
    }
    if !unknown.is_empty() {
        out.push(Insight::warn(
            InsightModality::Genomics,
            format!(
                "High-confidence variants in cancer driver genes: {}. Their effect is not annotated; \
                 run VEP or SnpEff to tell benign from damaging changes.",
                unknown.join(", ")
            ),
        ));
    }
    if altered.is_empty() && unknown.is_empty() {
        out.push(Insight::info(
            InsightModality::Genomics,
            format!("{} high-impact variants identified.", g.n_high_impact.max(g.high_impact.len() as u64)),
        ));
    }
}

fn check_indel_burden(g: &GenomicsSummary, out: &mut Vec<Insight>) {
    if g.snp_count + g.indel_count >= 100 {
        let indel_frac = g.indel_count as f64 / (g.snp_count + g.indel_count) as f64;
        if indel_frac > 0.3 {
            out.push(Insight::warn(
                InsightModality::Genomics,
                format!(
                    "High indel fraction ({:.1}%). This may indicate microsatellite instability \
                     (MSI) or BRCA-associated homologous recombination deficiency.",
                    indel_frac * 100.0
                ),
            ));
        }
    }
}

fn check_expression_breadth(t: &TranscriptomicsSummary, out: &mut Vec<Insight>) {
    if t.total_genes == 0 {
        out.push(Insight::warn(
            InsightModality::Transcriptomics,
            "No genes found in expression matrix. Check TSV format.".to_string(),
        ));
        return;
    }
    let pct = t.expressed_genes as f64 / t.total_genes as f64 * 100.0;
    if pct < 30.0 {
        out.push(Insight::warn(
            InsightModality::Transcriptomics,
            format!(
                "Only {:.1}% of genes ({}/{}) have TPM ≥ 1. Sample may have low RNA quality \
                 or represent a highly specialized cell type.",
                pct, t.expressed_genes, t.total_genes
            ),
        ));
    } else {
        out.push(Insight::info(
            InsightModality::Transcriptomics,
            format!(
                "{} of {} genes ({:.1}%) expressed at TPM ≥ 1.",
                t.expressed_genes, t.total_genes, pct
            ),
        ));
    }
}

fn check_differential_expression(
    t: &TranscriptomicsSummary,
    opts: &IntegrationOptions,
    out: &mut Vec<Insight>,
) {
    let Some(de) = &t.diff_expr else { return };
    let sig = significant_de(de, &opts.de).len();
    if sig == 0 {
        return;
    }
    if !de.iter().any(|r| !r.padj.is_nan()) {
        out.push(Insight::info(
            InsightModality::Transcriptomics,
            format!(
                "{sig} genes change by |log₂FC| ≥ {}, but without replicates no significance can \
                 be assigned.",
                opts.de.log2fc
            ),
        ));
        return;
    }
    let criterion = format!("padj < {} and |log₂FC| ≥ {}", opts.de.padj, opts.de.log2fc);
    if sig > 500 {
        out.push(Insight::crit(
            InsightModality::Transcriptomics,
            format!(
                "{sig} genes are differentially expressed ({criterion}) — large-scale \
                 transcriptional reprogramming."
            ),
        ));
    } else {
        out.push(Insight::info(
            InsightModality::Transcriptomics,
            format!("{sig} genes are differentially expressed ({criterion})."),
        ));
    }
}

/// Pathways and the variant annotation use gene symbols, not Ensembl ids.
fn check_gene_identifiers(t: &TranscriptomicsSummary, out: &mut Vec<Insight>) {
    let ensembl = t.gene_stats.keys().filter(|g| g.starts_with("ENS")).count();
    if ensembl * 2 > t.gene_stats.len() {
        out.push(Insight::warn(
            InsightModality::Transcriptomics,
            "Gene ids are Ensembl accessions. Pathway analysis and gene-level integration need gene \
             symbols; convert the first column to benefit from them.",
        ));
    }
}

fn check_global_methylation(
    e: &EpigenomicsSummary,
    opts: &IntegrationOptions,
    out: &mut Vec<Insight>,
) {
    if e.total_sites == 0 {
        out.push(Insight::warn(
            InsightModality::Epigenomics,
            "No methylation sites found in the epigenomics file.",
        ));
        return;
    }
    let pct = e.global_methylation_pct;
    // Arrays, RRBS and panels cover mostly unmethylated CpG islands, so the
    // cut-offs for whole-genome data do not apply to them.
    if e.total_sites >= 5_000_000 && pct < opts.global_meth_crit_below {
        out.push(Insight::crit(
            InsightModality::Epigenomics,
            format!(
                "Global methylation of {pct:.1}% is severely reduced (below {}%), as seen with \
                 chromosomal instability and loss of imprinting.",
                opts.global_meth_crit_below
            ),
        ));
    } else if e.total_sites >= 5_000_000 && pct < opts.global_meth_warn_below {
        out.push(Insight::warn(
            InsightModality::Epigenomics,
            format!(
                "Global methylation of {pct:.1}% is below the {}% expected for whole-genome data.",
                opts.global_meth_warn_below
            ),
        ));
    } else if pct < opts.global_meth_crit_below {
        out.push(Insight::warn(
            InsightModality::Epigenomics,
            format!(
                "Mean methylation of {pct:.1}% across {} sites is low. Arrays, RRBS and panels are \
                 enriched for unmethylated CpG islands; in whole-genome data this would mean global \
                 hypomethylation.",
                e.total_sites
            ),
        ));
    } else if pct > 90.0 {
        out.push(Insight::warn(
            InsightModality::Epigenomics,
            format!(
                "Global methylation of {pct:.1}% is unusually high. Possible incomplete bisulfite \
                 conversion or other technical artifact."
            ),
        ));
    } else {
        out.push(Insight::info(
            InsightModality::Epigenomics,
            format!("Global methylation: {pct:.1}% across {} CpG sites.", e.total_sites),
        ));
    }
}

fn check_cpg_islands(e: &EpigenomicsSummary, out: &mut Vec<Insight>) {
    let n = e.cpg_islands.len();
    if n > 0 {
        let methylated = e
            .cpg_islands
            .iter()
            .filter(|i| i.mean_methylation > 70.0)
            .count();
        if methylated > n / 2 {
            out.push(Insight::warn(
                InsightModality::Epigenomics,
                format!(
                    "{} of {} CpG islands ({:.0}%) are hypermethylated (mean > 70%). \
                     CpG island methylator phenotype (CIMP) suspected.",
                    methylated,
                    n,
                    methylated as f64 / n as f64 * 100.0
                ),
            ));
        } else {
            out.push(Insight::info(
                InsightModality::Epigenomics,
                format!("{} CpG islands detected.", n),
            ));
        }
    }
}

fn check_extreme_methylation(
    e: &EpigenomicsSummary,
    opts: &IntegrationOptions,
    out: &mut Vec<Insight>,
) {
    let hyper = e.hypermethylated.len();
    let hypo = e.hypomethylated.len();
    if hyper > 0 || hypo > 0 {
        out.push(Insight::info(
            InsightModality::Epigenomics,
            format!(
                "{hyper} hypermethylated regions (>{}%) and {hypo} hypomethylated regions (<{}%) detected.",
                opts.hypermeth_threshold, opts.hypometh_threshold
            ),
        ));
    }
}

fn check_cross_modality_correlation(
    correlations: &[ModalityCorrelation],
    opts: &IntegrationOptions,
    out: &mut Vec<Insight>,
) {
    for c in correlations {
        if c.rho.abs() < opts.correlation_insight_threshold || c.p_value >= 0.05 {
            continue;
        }
        let meaning = match (c.modality_a.as_str(), c.modality_b.as_str()) {
            ("transcriptomics", "epigenomics") if c.rho < 0.0 => {
                " Highly methylated genes are expressed less, as expected from promoter methylation."
            }
            ("transcriptomics", "epigenomics") => {
                " Highly methylated genes are expressed more, as expected from gene-body methylation."
            }
            _ => " Variant counts grow with gene length, which may explain part of this.",
        };
        out.push(Insight::info(
            InsightModality::Integration,
            format!(
                "Strong {}–{} correlation across {} genes ({}: ρ = {:.2}, p = {:.1e}).{meaning}",
                c.modality_a, c.modality_b, c.n_genes, c.measure, c.rho, c.p_value
            ),
        ));
    }
}

fn check_pathway_enrichment(enrichment: &[EnrichmentResult], out: &mut Vec<Insight>) {
    // An overlap that is not significant is not a finding.
    if let Some(top) = enrichment.first().filter(|t| t.padj < 0.05) {
        out.push(Insight::warn(
            InsightModality::Integration,
            format!(
                "Top enriched pathway: '{}' (padj = {:.2e}, {} of {} pathway genes carry a variant \
                 or are differentially expressed).",
                top.pathway_name, top.padj, top.overlap, top.pathway_size
            ),
        ));

        // Count significantly enriched pathways
        let n_sig = enrichment
            .iter()
            .filter(|r| !r.padj.is_nan() && r.padj < 0.05)
            .count();
        if n_sig > 3 {
            out.push(Insight::warn(
                InsightModality::Integration,
                format!(
                    "{} pathways are significantly enriched (padj < 0.05) in the multi-omic gene \
                     query, suggesting broad pathway dysregulation.",
                    n_sig
                ),
            ));
        }
    }
}

fn check_silencing_signature(
    genomics: &GenomicsSummary,
    transcr: &TranscriptomicsSummary,
    epigen: Option<&EpigenomicsSummary>,
    out: &mut Vec<Insight>,
) {
    let low: std::collections::HashSet<&str> =
        transcr.low_expression_genes.iter().map(String::as_str).collect();
    let mut silenced: Vec<&str> =
        genomics.high_impact_genes.iter().map(String::as_str).filter(|g| low.contains(g)).collect();
    if silenced.is_empty() {
        return;
    }
    silenced.sort_unstable();
    let methylated: Vec<&str> = silenced
        .iter()
        .copied()
        .filter(|g| epigen.and_then(|e| e.gene_methylation.get(*g)).is_some_and(|m| *m > 70.0))
        .collect();

    if !methylated.is_empty() {
        out.push(Insight::crit(
            InsightModality::Integration,
            format!(
                "Multi-omic silencing signature: {} carry a high-impact variant, are not expressed \
                 and are heavily methylated — consistent with two-hit inactivation.",
                examples(&methylated)
            ),
        ));
    } else {
        out.push(Insight::warn(
            InsightModality::Integration,
            format!(
                "{} carry a high-impact variant and are not expressed. The variant may cause the \
                 loss, or the gene is simply inactive in this tissue.",
                examples(&silenced)
            ),
        ));
    }
}

/// "A, B, C and 4 more"
fn examples(genes: &[&str]) -> String {
    let shown = genes.iter().take(3).copied().collect::<Vec<_>>().join(", ");
    match genes.len() {
        0..=3 => shown,
        n => format!("{shown} and {} more", n - 3),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testutil::*;

    fn run(m: Modalities, opts: &IntegrationOptions) -> String {
        derive_insights(&m, opts, &[], &[])
            .iter()
            .map(|i| format!("{} {}\n", i.level.as_str(), i.message))
            .collect()
    }

    #[test]
    fn titv_warning_follows_the_configured_limits() {
        let mut g = genomics(&["X"]);
        g.snp_count = 5000;
        g.titv_ratio = 1.7;
        let m = Modalities { genomics: Some(&g), ..Default::default() };
        assert!(run(m, &Default::default()).contains("Ti/Tv ratio of 1.70 is below 1.8"));
        let relaxed = IntegrationOptions { titv_warn_below: 1.5, ..Default::default() };
        assert!(!run(m, &relaxed).contains("Ti/Tv ratio of"));
    }

    #[test]
    fn unannotated_driver_variants_are_not_called_pathogenic() {
        let mut g = genomics(&["TP53"]);
        fn m(g: &GenomicsSummary) -> Modalities<'_> {
            Modalities { genomics: Some(g), ..Default::default() }
        }
        assert!(run(m(&g), &Default::default()).contains("CRIT Protein-altering"));
        g.high_impact[0].impact = None;
        let text = run(m(&g), &Default::default());
        assert!(!text.contains("CRIT") && text.contains("effect is not annotated"), "{text}");
    }

    #[test]
    fn array_data_is_not_reported_as_global_hypomethylation() {
        let mut e = epigenomics([]);
        (e.total_sites, e.global_methylation_pct) = (850_000, 38.0);
        fn m(e: &EpigenomicsSummary) -> Modalities<'_> {
            Modalities { epigenomics: Some(e), ..Default::default() }
        }
        assert!(!run(m(&e), &Default::default()).contains("CRIT"));
        e.total_sites = 28_000_000;
        assert!(run(m(&e), &Default::default()).contains("CRIT Global methylation of 38.0%"));
    }

    #[test]
    fn ensembl_ids_are_pointed_out() {
        let t = transcriptomics((0..5).map(|i| (format!("ENSG0000000{i}.4"), 5.0)));
        let m = Modalities { transcriptomics: Some(&t), ..Default::default() };
        assert!(run(m, &Default::default()).contains("Ensembl"));
    }
}
