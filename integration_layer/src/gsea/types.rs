//! Public result type for GSEA analysis.

use serde::{Deserialize, Serialize};

/// Result of GSEA pre-ranked enrichment for one gene set.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GseaResult {
    /// Pathway / gene-set identifier (e.g. "hsa04110").
    pub pathway_id: String,
    /// Human-readable name.
    pub pathway_name: String,
    /// Enrichment score in [−1, 1]: largest deviation of the running sum.
    pub es: f64,
    /// ES divided by the mean |ES| of random sets of the same size and sign;
    /// NaN when no random set reached that sign.
    #[serde(deserialize_with = "nan_if_null")]
    pub nes: f64,
    /// p-value among random sets with an ES of the same sign.
    pub p_value: f64,
    /// Benjamini-Hochberg adjusted p-value.
    pub padj: f64,
    /// Number of pathway genes that appear in the ranked list.
    pub n_genes_pathway: usize,
    /// Total number of genes in the ranked list.
    pub n_genes_ranked: usize,
    /// Members up to the peak (positive ES) or from the trough on (negative ES).
    pub leading_edge: Vec<String>,
    /// Running sum at every rank, for plotting. Left out of pipeline reports.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub running_sum: Vec<f64>,
}

/// JSON has no NaN: it is written as `null` and must read back as NaN.
fn nan_if_null<'de, D: serde::Deserializer<'de>>(d: D) -> Result<f64, D::Error> {
    Ok(Option::<f64>::deserialize(d)?.unwrap_or(f64::NAN))
}
