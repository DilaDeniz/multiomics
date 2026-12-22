use std::collections::{HashMap, HashSet};
use serde::{Deserialize, Serialize};

use transcriptomics_core::{significant_de, DeThresholds, DiffExprResult};

use crate::paradox::{GeneParadox, ParadoxKind};
use crate::Modalities;

/// Regulatory state of a gene derived from its multi-modal molecular profile.
///
/// Based on Roadmap Epigenomics chromatin state logic (Roadmap Epigenomics
/// Consortium, Nature 2015) simplified to three measurable modalities.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum GeneState {
    /// Expressed (TPM ≥ 10) with low or absent methylation (< 30%).
    /// Consistent with an active promoter and open chromatin.
    Active,
    /// Not expressed (TPM < 1) with high methylation (> 70%) or a silencing variant.
    /// Consistent with a repressed or imprinted locus.
    Silenced,
    /// Low expression (TPM 1–10) with low methylation (< 30%).
    /// Gene is accessible but not strongly transcribed; may be primed for activation.
    Poised,
    /// Low expression (TPM 1–10) with high methylation (> 70%).
    /// Conflicting marks reminiscent of bivalent stem-cell promoters.
    Bivalent,
    /// Carries a high-impact variant that co-occurs with significant differential
    /// expression. The variant may drive the expression change.
    VariantDriven,
    /// Multi-modal contradiction detected (e.g., methylated but expressed).
    /// See the paradox report for details.
    Paradoxical,
    /// Gene observed in at least one modality but state could not be determined.
    Unknown,
}

impl GeneState {
    pub fn as_str(&self) -> &'static str {
        match self {
            GeneState::Active => "ACTIVE",
            GeneState::Silenced => "SILENCED",
            GeneState::Poised => "POISED",
            GeneState::Bivalent => "BIVALENT",
            GeneState::VariantDriven => "VARIANT_DRIVEN",
            GeneState::Paradoxical => "PARADOXICAL",
            GeneState::Unknown => "UNKNOWN",
        }
    }

    /// CSS color for the HTML report.
    pub fn html_color(&self) -> &'static str {
        match self {
            GeneState::Active => "#27ae60",        // green
            GeneState::Silenced => "#7f8c8d",      // grey
            GeneState::Poised => "#f39c12",        // amber
            GeneState::Bivalent => "#8e44ad",      // purple
            GeneState::VariantDriven => "#e74c3c", // red
            GeneState::Paradoxical => "#e67e22",   // orange
            GeneState::Unknown => "#bdc3c7",       // light grey
        }
    }

    /// Sort priority: lower = higher priority (shown first in table).
    fn priority(&self) -> u8 {
        match self {
            GeneState::VariantDriven => 0,
            GeneState::Paradoxical => 1,
            GeneState::Silenced => 2,
            GeneState::Active => 3,
            GeneState::Bivalent => 4,
            GeneState::Poised => 5,
            GeneState::Unknown => 6,
        }
    }
}

/// The full regulatory profile of a single gene across all modalities.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GeneRegulatoryProfile {
    pub gene: String,
    pub state: GeneState,
    /// Mean TPM across samples (None if not observed in transcriptomics).
    pub mean_tpm: Option<f64>,
    /// Mean methylation at annotated CpG sites (None if not in BED annotation).
    pub mean_methylation: Option<f64>,
    /// Whether a high-impact variant is present.
    pub has_variant: bool,
    /// Max QUAL among variants for this gene.
    pub max_variant_qual: Option<f32>,
    /// log2 fold-change if DE results are available.
    pub log2_fold_change: Option<f64>,
    /// BH-adjusted p-value for DE.
    pub padj: Option<f64>,
    /// Human-readable description of the state assignment.
    pub description: String,
}

/// Classify every gene that appears in at least one modality into a regulatory state.
///
/// Returns all profiles sorted by state priority (VariantDriven, Paradoxical
/// first), then by mean TPM descending, then by name.
pub fn classify_gene_states(
    m: &Modalities,
    paradoxes: &[GeneParadox],
    de_cutoffs: &DeThresholds,
) -> Vec<GeneRegulatoryProfile> {
    // MethylatedButExpressed is the clearest regulatory paradox
    let paradox_genes: HashSet<&str> = paradoxes
        .iter()
        .filter(|p| p.kind == ParadoxKind::MethylatedButExpressed)
        .map(|p| p.gene.as_str())
        .collect();

    let mut gene_max_qual: HashMap<&str, f32> = HashMap::new();
    let mut variant_gene_set: HashSet<&str> = HashSet::new();
    if let Some(g) = m.genomics {
        variant_gene_set.extend(g.high_impact_genes.iter().map(String::as_str));
        for v in &g.high_impact {
            if let Some(gene) = &v.gene {
                let q = gene_max_qual.entry(gene).or_insert(0.0);
                *q = q.max(v.qual);
            }
        }
    }

    let de = m.transcriptomics.and_then(|t| t.diff_expr.as_deref()).unwrap_or_default();
    let de_map: HashMap<&str, &DiffExprResult> = de.iter().map(|r| (r.gene_id.as_str(), r)).collect();
    let de_significant: HashSet<&str> = if de.iter().any(|r| !r.padj.is_nan()) {
        significant_de(de, de_cutoffs).into_iter().map(|r| r.gene_id.as_str()).collect()
    } else {
        HashSet::new()
    };

    let no_stats = Default::default();
    let gene_stats = m.transcriptomics.map_or(&no_stats, |t| &t.gene_stats);
    let no_methylation = Default::default();
    let methylation = m.epigenomics.map_or(&no_methylation, |e| &e.gene_methylation);

    let all_genes: HashSet<&str> = variant_gene_set
        .iter()
        .copied()
        .chain(gene_stats.keys().map(String::as_str))
        .chain(methylation.keys().map(String::as_str))
        .collect();

    // Classify each gene
    let mut profiles: Vec<GeneRegulatoryProfile> = all_genes
        .into_iter()
        .map(|gene| {
            let mean_tpm = gene_stats.get(gene).map(|s| s.mean);
            let mean_meth = methylation.get(gene).copied();
            let has_variant = variant_gene_set.contains(gene);
            let max_variant_qual = gene_max_qual.get(gene).copied();
            let de = de_map.get(gene).copied();
            let log2_fold_change = de.map(|d| d.log2_fold_change);
            let padj = de.map(|d| d.padj).filter(|p| !p.is_nan());

            let state = classify_single_gene(
                mean_tpm,
                mean_meth,
                has_variant,
                de_significant.contains(gene),
                paradox_genes.contains(gene),
            );

            let description = build_description(&state, mean_tpm, mean_meth, max_variant_qual, log2_fold_change, padj);

            GeneRegulatoryProfile {
                gene: gene.to_string(),
                state,
                mean_tpm,
                mean_methylation: mean_meth,
                has_variant,
                max_variant_qual,
                log2_fold_change,
                padj,
                description,
            }
        })
        .collect();

    // Sort: by state priority ascending, then mean_tpm descending within each group
    profiles.sort_by(|a, b| {
        let pa = a.state.priority();
        let pb = b.state.priority();
        pa.cmp(&pb).then_with(|| {
            let ta = a.mean_tpm.unwrap_or(0.0);
            let tb = b.mean_tpm.unwrap_or(0.0);
            tb.partial_cmp(&ta)
                .unwrap_or(std::cmp::Ordering::Equal)
                .then_with(|| a.gene.cmp(&b.gene))
        })
    });

    profiles
}

/// Classify a single gene into a GeneState using the priority logic.
fn classify_single_gene(
    mean_tpm: Option<f64>,
    mean_meth: Option<f64>,
    has_variant: bool,
    is_de: bool,
    is_paradoxical: bool,
) -> GeneState {
    // VARIANT_DRIVEN: variant + significant DE
    if has_variant && is_de {
        return GeneState::VariantDriven;
    }

    // PARADOXICAL: MethylatedButExpressed flagged
    if is_paradoxical {
        return GeneState::Paradoxical;
    }

    // SILENCED: TPM < 1 AND (high methylation > 70% OR has variant)
    if mean_tpm.map(|t| t < 1.0).unwrap_or(false)
        && (mean_meth.map(|m| m > 70.0).unwrap_or(false) || has_variant)
    {
        return GeneState::Silenced;
    }

    // ACTIVE: TPM >= 10 AND low or absent methylation (absent = assume active)
    if mean_tpm.map(|t| t >= 10.0).unwrap_or(false)
        && mean_meth.map(|m| m < 30.0).unwrap_or(true)
    {
        return GeneState::Active;
    }

    // BIVALENT: TPM 1–10 AND high methylation > 70%
    if mean_tpm.map(|t| (1.0..10.0).contains(&t)).unwrap_or(false)
        && mean_meth.map(|m| m > 70.0).unwrap_or(false)
    {
        return GeneState::Bivalent;
    }

    // POISED: TPM 1–10 AND low methylation < 30%
    if mean_tpm.map(|t| (1.0..10.0).contains(&t)).unwrap_or(false)
        && mean_meth.map(|m| m < 30.0).unwrap_or(false)
    {
        return GeneState::Poised;
    }

    // ACTIVE fallback: expressed regardless of methylation data
    if mean_tpm.map(|t| t >= 10.0).unwrap_or(false) {
        return GeneState::Active;
    }

    GeneState::Unknown
}

/// Build a human-readable description for a gene profile.
fn build_description(
    state: &GeneState,
    mean_tpm: Option<f64>,
    mean_meth: Option<f64>,
    max_variant_qual: Option<f32>,
    log2_fold_change: Option<f64>,
    padj: Option<f64>,
) -> String {
    match state {
        GeneState::Active => {
            let tpm_str = mean_tpm.map(|t| format!("TPM={t:.1}")).unwrap_or_else(|| "TPM=N/A".to_string());
            let meth_str = mean_meth
                .map(|m| format!(", methylation {m:.1}%"))
                .unwrap_or_else(|| ", no methylation data".to_string());
            format!("Expressed ({tpm_str}{meth_str})")
        }
        GeneState::Silenced => {
            let tpm_str = mean_tpm.map(|t| format!("TPM={t:.2}")).unwrap_or_else(|| "TPM=N/A".to_string());
            let meth_str = mean_meth
                .map(|m| format!(", methylation {m:.1}%"))
                .unwrap_or_default();
            format!("Silent ({tpm_str}{meth_str})")
        }
        GeneState::Poised => {
            let tpm_str = mean_tpm.map(|t| format!("{t:.1}")).unwrap_or_else(|| "N/A".to_string());
            let meth_str = mean_meth.map(|m| format!("{m:.1}%")).unwrap_or_else(|| "N/A".to_string());
            format!("Low expression (TPM={tpm_str}) with low methylation ({meth_str}): the gene is accessible but not actively transcribed")
        }
        GeneState::Bivalent => {
            let tpm_str = mean_tpm.map(|t| format!("{t:.1}")).unwrap_or_else(|| "N/A".to_string());
            let meth_str = mean_meth.map(|m| format!("{m:.1}%")).unwrap_or_else(|| "N/A".to_string());
            format!("Low expression (TPM={tpm_str}) with high methylation ({meth_str}): conflicting bivalent marks")
        }
        GeneState::VariantDriven => {
            let qual_str = max_variant_qual
                .filter(|q| *q > 0.0)
                .map(|q| format!(" (QUAL={q:.0})"))
                .unwrap_or_default();
            let lfc_str = log2_fold_change
                .map(|l| format!("{l:.2}"))
                .unwrap_or_else(|| "N/A".to_string());
            let padj_str = padj
                .map(|p| format!("{p:.2e}"))
                .unwrap_or_else(|| "N/A".to_string());
            format!("Variant{qual_str} co-occurs with log2FC={lfc_str} (padj={padj_str})")
        }
        GeneState::Paradoxical => {
            let meth_str = mean_meth.map(|m| format!("{m:.1}%")).unwrap_or_else(|| "N/A".to_string());
            let tpm_str = mean_tpm.map(|t| format!("{t:.1}")).unwrap_or_else(|| "N/A".to_string());
            format!("Methylated ({meth_str}) but actively expressed (TPM={tpm_str}): conflicting signals")
        }
        GeneState::Unknown => {
            "State could not be determined from available multi-modal data".to_string()
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testutil::*;

    #[test]
    fn states_follow_the_documented_rules() {
        let g = genomics(&["DRIVEN", "LOST"]);
        let mut t = transcriptomics(
            [("DRIVEN", 20.0), ("LOST", 0.2), ("ON", 50.0), ("LOW", 3.0), ("BI", 3.0), ("OFF", 0.1)]
                .map(|(g, v)| (g.to_string(), v)),
        );
        t.diff_expr = Some(vec![de("DRIVEN", 3.0, 1e-4), de("ON", 0.0, 0.9)]);
        let e = epigenomics([("ON", 10.0), ("LOW", 10.0), ("BI", 85.0), ("OFF", 95.0)].map(|(g, v)| (g.to_string(), v)));
        let m = Modalities { genomics: Some(&g), transcriptomics: Some(&t), epigenomics: Some(&e) };
        let states = classify_gene_states(&m, &[], &DeThresholds::default());
        let of = |n: &str| states.iter().find(|s| s.gene == n).unwrap().state.as_str();
        assert_eq!(
            ["DRIVEN", "LOST", "ON", "LOW", "BI", "OFF"].map(of),
            ["VARIANT_DRIVEN", "SILENCED", "ACTIVE", "POISED", "BIVALENT", "SILENCED"]
        );
        assert_eq!(states[0].gene, "DRIVEN");
    }
}
