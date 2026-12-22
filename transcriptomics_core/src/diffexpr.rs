use biomics_core::statistics::{benjamini_hochberg, welch_t_test};

use crate::types::{DiffExprResult, GeneRecord};

/// Compute differential expression for all genes using Welch's t-test + BH FDR.
///
/// `group1` and `group2` are sample column indices; fold changes are group 2
/// over group 1. When a group has fewer than two samples, no variance can be
/// estimated: `p_value` and `padj` are `f64::NAN` and only the fold change is
/// reported.
///
/// ## Log₂ transform
/// All TPM values are transformed as log₂(TPM + 0.5) before testing. The
/// pseudocount of 0.5 prevents –∞ for zero-expression genes while being
/// smaller than typical expressed-gene TPM levels (≥ 1).
///
/// ## Output
/// Results are BH-corrected across all genes with a valid p-value, then
/// sorted by ascending `padj` (NaN entries last).
pub fn differential_expression(
    records: &[GeneRecord],
    group1: &[usize],
    group2: &[usize],
) -> Vec<DiffExprResult> {
    let can_test = group1.len() >= 2 && group2.len() >= 2;
    let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len().max(1) as f64;

    // Compute log₂FC and, if possible, raw p-values
    let mut results: Vec<DiffExprResult> = records
        .iter()
        .map(|r| {
            let pick = |idx: &[usize]| -> Vec<f64> { idx.iter().map(|&i| r.samples[i]).collect() };
            let log = |v: &[f64]| -> Vec<f64> { v.iter().map(|&x| (x + 0.5).log2()).collect() };
            let (raw1, raw2) = (pick(group1), pick(group2));
            let (g1, g2) = (log(&raw1), log(&raw2));

            DiffExprResult {
                gene_id: r.gene_id.clone(),
                log2_fold_change: mean(&g2) - mean(&g1),
                mean_s1: mean(&raw1),
                mean_s2: mean(&raw2),
                p_value: if can_test {
                    welch_t_test(&g1, &g2).map_or(f64::NAN, |(_, p)| p)
                } else {
                    f64::NAN
                },
                padj: f64::NAN, // filled in below
            }
        })
        .collect();

    // Apply BH FDR correction to the subset with valid p-values
    if can_test {
        let valid_indices: Vec<usize> = results
            .iter()
            .enumerate()
            .filter(|(_, r)| !r.p_value.is_nan())
            .map(|(i, _)| i)
            .collect();

        if !valid_indices.is_empty() {
            let pvals: Vec<f64> = valid_indices.iter().map(|&i| results[i].p_value).collect();
            let padj_vals = benjamini_hochberg(&pvals);
            for (vi, &orig_i) in valid_indices.iter().enumerate() {
                results[orig_i].padj = padj_vals[vi];
            }
        }
    }

    sort_results(&mut results);
    results
}

/// Most significant first (by padj, NaN last), then by |log2FC|, then by name.
pub(crate) fn sort_results(results: &mut [DiffExprResult]) {
    results.sort_unstable_by(|a, b| {
        a.padj
            .is_nan()
            .cmp(&b.padj.is_nan())
            .then_with(|| a.padj.partial_cmp(&b.padj).unwrap_or(std::cmp::Ordering::Equal))
            .then_with(|| b.log2_fold_change.abs().total_cmp(&a.log2_fold_change.abs()))
            .then_with(|| a.gene_id.cmp(&b.gene_id))
    });
}

/// Cut-offs for calling a gene differentially expressed.
#[derive(Debug, Clone, Copy)]
pub struct DeThresholds {
    pub padj: f64,
    pub log2fc: f64,
    /// Minimum mean expression in at least one group.
    pub min_expression: f64,
}

impl Default for DeThresholds {
    fn default() -> Self {
        Self { padj: 0.05, log2fc: 1.0, min_expression: 1.0 }
    }
}

/// Return the results that pass the thresholds.
///
/// Without replicates no gene has a p-value; the fold change alone decides
/// then. A gene without `padj` in a *tested* data set was filtered out and is
/// not significant.
pub fn significant_de<'a>(
    results: &'a [DiffExprResult],
    t: &DeThresholds,
) -> Vec<&'a DiffExprResult> {
    let tested = results.iter().any(|r| !r.padj.is_nan());
    results
        .iter()
        .filter(|r| {
            r.mean_s1.max(r.mean_s2) >= t.min_expression
                && r.log2_fold_change.abs() >= t.log2fc
                && (!tested || r.padj < t.padj)
        })
        .collect()
}

/// Gene IDs of [`significant_de`].
pub fn significant_de_genes(results: &[DiffExprResult], t: &DeThresholds) -> Vec<String> {
    significant_de(results, t).into_iter().map(|r| r.gene_id.clone()).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(g: &str, v: &[f64]) -> GeneRecord {
        GeneRecord { gene_id: g.into(), samples: v.to_vec() }
    }

    #[test]
    fn groups_need_not_be_contiguous() {
        let r = [rec("UP", &[1.0, 100.0, 1.2, 110.0]), rec("FLAT", &[9.0, 9.1, 9.2, 8.9])];
        let de = differential_expression(&r, &[0, 2], &[1, 3]);
        assert_eq!(de[0].gene_id, "UP");
        assert!(de[0].log2_fold_change > 5.0);
        assert_eq!(significant_de_genes(&de, &DeThresholds::default()), ["UP"]);
    }

    #[test]
    fn untested_genes_are_significant_only_without_replicates() {
        let r = [rec("A", &[1.0, 50.0])];
        let de = differential_expression(&r, &[0], &[1]);
        assert!(de[0].padj.is_nan());
        assert_eq!(significant_de_genes(&de, &DeThresholds::default()), ["A"]);

        // Same NaN in a tested data set means "filtered out".
        let mut other = de[0].clone();
        other.gene_id = "B".into();
        other.padj = 0.9;
        assert!(significant_de_genes(&[de[0].clone(), other], &DeThresholds::default()).is_empty());
    }
}
