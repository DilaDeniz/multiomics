use serde::{Deserialize, Serialize};
use std::collections::HashMap;

/// One row from the expression matrix TSV.
///
/// The TSV header row provides sample names; subsequent rows are:
/// `gene_id\tsample1_tpm\tsample2_tpm\t...`
#[derive(Debug, Clone)]
pub struct GeneRecord {
    pub gene_id: String,
    /// TPM values, one per sample column, in header order.
    pub samples: Vec<f64>,
}

/// Per-gene descriptive statistics across samples.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GeneStats {
    pub mean: f64,
    pub std: f64,
    pub max: f64,
}

/// Differential expression result for one gene.
///
/// With fewer than two samples in a group, `p_value` and `padj` are `f64::NAN`
/// (no within-group variance to estimate). Otherwise they come from Welch's
/// t-test (TPM) or the negative-binomial Wald test (raw counts).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DiffExprResult {
    pub gene_id: String,
    /// log₂(mean_group2 / mean_group1) — positive = up in group 2.
    pub log2_fold_change: f64,
    pub mean_s1: f64,
    pub mean_s2: f64,
    /// Two-tailed p-value. NaN when a group has a single sample.
    #[serde(deserialize_with = "nan_if_null")]
    pub p_value: f64,
    /// Benjamini-Hochberg adjusted p-value. NaN when untested or filtered out.
    #[serde(deserialize_with = "nan_if_null")]
    pub padj: f64,
}

/// JSON has no NaN: it is written as `null` and must read back as NaN.
fn nan_if_null<'de, D: serde::Deserializer<'de>>(d: D) -> Result<f64, D::Error> {
    Ok(Option::<f64>::deserialize(d)?.unwrap_or(f64::NAN))
}

/// Samples projected onto the first two principal components of log₂(TPM + 1)
/// over the most variable genes.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SamplePca {
    pub labels: Vec<String>,
    pub points: Vec<[f64; 2]>,
    /// Fraction of the total variance on each axis.
    pub explained_variance_ratio: Vec<f64>,
    /// Number of genes used.
    pub n_genes: usize,
}

/// Final summary produced by `TranscriptomicsAccum::finalize`.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct TranscriptomicsSummary {
    pub total_genes: u64,
    /// Genes with mean expression at or above the threshold (default 1 TPM/CPM).
    pub expressed_genes: u64,
    pub low_expression_genes: Vec<String>,
    pub gene_stats: HashMap<String, GeneStats>,
    /// Top expressed genes by mean, sorted descending (100 unless configured).
    pub top_100_expressed: Vec<(String, f64)>,
    /// Differential expression results (populated when n_samples ≥ 2).
    pub diff_expr: Option<Vec<DiffExprResult>>,
    pub sample_count: usize,
    pub sample_names: Vec<String>,
    /// Test behind `diff_expr`.
    #[serde(default)]
    pub de_method: Option<String>,
    /// Sample names of group 1 (control) and group 2 (case) in `diff_expr`.
    #[serde(default)]
    pub de_groups: Option<[Vec<String>; 2]>,
    /// Sample-level PCA; needs at least three samples.
    #[serde(default)]
    pub sample_pca: Option<SamplePca>,
}

/// Run-time settings for the transcriptomics analysis.
#[derive(Debug, Clone)]
pub struct TranscriptomicsOptions {
    /// Mean expression at which a gene counts as expressed.
    pub expressed_tpm: f64,
    pub top_n_expressed: usize,
    /// Differential expression results kept, most significant first.
    pub max_de_genes: usize,
    /// Values are raw counts: use the DESeq2-style model, summarise as CPM.
    pub raw_counts: bool,
    /// Names of the control and case samples. When unset, the first half of
    /// the columns is compared with the second half.
    pub groups: Option<[Vec<String>; 2]>,
    /// Records per parallel task; 0 = automatic.
    pub chunk_size: usize,
}

impl Default for TranscriptomicsOptions {
    fn default() -> Self {
        Self {
            expressed_tpm: 1.0,
            top_n_expressed: 100,
            max_de_genes: 50_000,
            raw_counts: false,
            groups: None,
            chunk_size: 0,
        }
    }
}
