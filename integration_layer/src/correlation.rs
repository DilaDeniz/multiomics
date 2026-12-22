//! Gene-level correlation between modalities and the joint feature matrices.

use ndarray::Array2;
use serde::{Deserialize, Serialize};

use biomics_core::statistics::{spearman_r, t_pvalue};

use crate::Modalities;

/// Fewer shared genes than this say nothing about a correlation.
pub const MIN_SHARED_GENES: usize = 10;

/// Spearman correlation of two modalities across genes.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ModalityCorrelation {
    pub modality_a: String,
    pub modality_b: String,
    /// What was compared, e.g. "variants per gene vs mean expression".
    pub measure: String,
    pub rho: f64,
    /// Two-sided p-value (t approximation).
    pub p_value: f64,
    pub n_genes: usize,
}

/// Correlate every pair of modalities over the genes observed in both.
///
/// - Genomics contributes the number of variants per annotated gene. A measured
///   gene without a variant counts as zero.
/// - Transcriptomics contributes mean expression, epigenomics mean methylation.
///
/// Rank correlation is used because all three are far from normal. Variant
/// counts are not corrected for gene length. Pairs with fewer than
/// [`MIN_SHARED_GENES`] genes, or without variation, are left out.
pub fn correlate_modalities(m: &Modalities) -> Vec<ModalityCorrelation> {
    let variants = m.genomics.map(|g| &g.gene_variant_counts).filter(|c| !c.is_empty());
    let expression = m.transcriptomics.map(|t| &t.gene_stats);
    let methylation = m.epigenomics.map(|e| &e.gene_methylation);

    let count = |gene: &String| variants.and_then(|v| v.get(gene)).copied().unwrap_or(0) as f64;
    let mut out = Vec::new();
    let mut push = |a: &str, b: &str, measure: &str, pairs: Vec<(f64, f64)>| {
        let (x, y): (Vec<f64>, Vec<f64>) = pairs.into_iter().unzip();
        let varies = |v: &[f64]| v.iter().any(|e| *e != v[0]);
        if x.len() < MIN_SHARED_GENES || !varies(&x) || !varies(&y) {
            return;
        }
        let rho = spearman_r(&x, &y);
        let df = x.len() as f64 - 2.0;
        let t = rho * (df / (1.0 - rho * rho).max(f64::MIN_POSITIVE)).sqrt();
        out.push(ModalityCorrelation {
            modality_a: a.into(),
            modality_b: b.into(),
            measure: measure.into(),
            rho,
            p_value: t_pvalue(t, df),
            n_genes: x.len(),
        });
    };

    if let (Some(_), Some(e)) = (variants, expression) {
        let pairs = e.iter().map(|(g, s)| (count(g), s.mean)).collect();
        push("genomics", "transcriptomics", "variants per gene vs mean expression", pairs);
    }
    if let (Some(_), Some(me)) = (variants, methylation) {
        let pairs = me.iter().map(|(g, v)| (count(g), *v)).collect();
        push("genomics", "epigenomics", "variants per gene vs mean methylation", pairs);
    }
    if let (Some(e), Some(me)) = (expression, methylation) {
        let pairs = me.iter().filter_map(|(g, v)| Some((e.get(g)?.mean, *v))).collect();
        push("transcriptomics", "epigenomics", "mean expression vs mean methylation", pairs);
    }
    out
}

/// Symmetric matrix ordered genomics, transcriptomics, epigenomics. `None`
/// marks a pair that could not be computed.
pub fn correlation_matrix(pairs: &[ModalityCorrelation]) -> Vec<Vec<Option<f64>>> {
    const ORDER: [&str; 3] = ["genomics", "transcriptomics", "epigenomics"];
    let find = |a: &str, b: &str| {
        pairs
            .iter()
            .find(|p| (p.modality_a == a && p.modality_b == b) || (p.modality_a == b && p.modality_b == a))
            .map(|p| p.rho)
    };
    ORDER
        .iter()
        .map(|a| ORDER.iter().map(|b| if a == b { Some(1.0) } else { find(a, b) }).collect())
        .collect()
}

/// One modality as a genes × features matrix.
pub struct GeneView {
    pub name: &'static str,
    pub features: Vec<&'static str>,
    pub data: Array2<f64>,
}

/// Per-modality feature matrices over the genes shared by all modalities.
///
/// `None` unless at least two modalities share [`MIN_SHARED_GENES`] genes.
/// Features without variation are dropped.
pub fn gene_views(m: &Modalities) -> Option<(Vec<String>, Vec<GeneView>)> {
    let g = m.genomics.filter(|g| !g.gene_variant_counts.is_empty());
    let t = m.transcriptomics.filter(|t| !t.gene_stats.is_empty());
    let e = m.epigenomics.filter(|e| !e.gene_methylation.is_empty());

    let mut genes: Vec<String> = match (t, e) {
        (Some(t), Some(e)) => {
            t.gene_stats.keys().filter(|k| e.gene_methylation.contains_key(*k)).cloned().collect()
        }
        (Some(t), None) => t.gene_stats.keys().cloned().collect(),
        (None, Some(e)) => e.gene_methylation.keys().cloned().collect(),
        (None, None) => return None,
    };
    genes.sort_unstable();
    if genes.len() < MIN_SHARED_GENES {
        return None;
    }

    let mut views = Vec::new();
    let mut add = |name, columns: Vec<(&'static str, Vec<f64>)>| {
        let kept: Vec<_> =
            columns.into_iter().filter(|(_, c)| c.iter().any(|v| *v != c[0])).collect();
        if !kept.is_empty() {
            let data = Array2::from_shape_fn((genes.len(), kept.len()), |(i, j)| kept[j].1[i]);
            views.push(GeneView { name, features: kept.iter().map(|k| k.0).collect(), data });
        }
    };

    if let Some(g) = g {
        let mut high: std::collections::HashMap<&str, u32> = Default::default();
        for gene in g.high_impact.iter().filter_map(|v| v.gene.as_deref()) {
            *high.entry(gene).or_default() += 1;
        }
        let ln1p = |n: f64| n.ln_1p();
        add("genomics", vec![
            ("variants", genes.iter().map(|k| ln1p(g.gene_variant_counts.get(k).copied().unwrap_or(0) as f64)).collect()),
            ("high-impact variants", genes.iter().map(|k| ln1p(high.get(k.as_str()).copied().unwrap_or(0) as f64)).collect()),
        ]);
    }
    if let Some(t) = t {
        let stat = |f: fn(&transcriptomics_core::GeneStats) -> f64| -> Vec<f64> {
            genes.iter().map(|k| (f(&t.gene_stats[k]) + 1.0).log2()).collect()
        };
        let mut columns = vec![("mean expression", stat(|s| s.mean)), ("variability", stat(|s| s.std))];
        if let Some(de) = &t.diff_expr {
            let lfc: std::collections::HashMap<&str, f64> =
                de.iter().map(|r| (r.gene_id.as_str(), r.log2_fold_change)).collect();
            columns.push((
                "log2 fold change",
                genes.iter().map(|k| lfc.get(k.as_str()).copied().filter(|v| v.is_finite()).unwrap_or(0.0)).collect(),
            ));
        }
        add("transcriptomics", columns);
    }
    if let Some(e) = e {
        add("epigenomics", vec![("mean methylation", genes.iter().map(|k| e.gene_methylation[k]).collect())]);
    }
    (views.len() >= 2).then_some((genes, views))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testutil::*;

    #[test]
    fn opposite_expression_and_methylation_give_rho_minus_one() {
        let t = transcriptomics((0..12).map(|i| (format!("G{i}"), i as f64)));
        let e = epigenomics((0..12).map(|i| (format!("G{i}"), 90.0 - i as f64)));
        let m = Modalities { transcriptomics: Some(&t), epigenomics: Some(&e), ..Default::default() };
        let c = correlate_modalities(&m);
        assert_eq!((c.len(), c[0].n_genes), (1, 12));
        assert!((c[0].rho + 1.0).abs() < 1e-12 && c[0].p_value < 1e-6);
        let matrix = correlation_matrix(&c);
        assert_eq!(matrix[0][1], None);
        assert_eq!(matrix[1][2], matrix[2][1]);
        assert!(matrix[1][2].is_some());
    }

    #[test]
    fn unrelated_gene_sets_are_not_correlated() {
        let t = transcriptomics((0..50).map(|i| (format!("G{i}"), i as f64)));
        let e = epigenomics((0..50).map(|i| (format!("H{i}"), i as f64)));
        let m = Modalities { transcriptomics: Some(&t), epigenomics: Some(&e), ..Default::default() };
        assert!(correlate_modalities(&m).is_empty());
        assert!(gene_views(&m).is_none());
    }

    #[test]
    fn genes_without_variants_count_as_zero() {
        let g = genomics(&["G0", "G0", "G1"]);
        let t = transcriptomics((0..20).map(|i| (format!("G{i}"), 40.0 - i as f64)));
        let m = Modalities { genomics: Some(&g), transcriptomics: Some(&t), ..Default::default() };
        let c = correlate_modalities(&m);
        assert_eq!(c[0].n_genes, 20);
        assert!(c[0].rho > 0.4);
        let (genes, views) = gene_views(&m).unwrap();
        assert_eq!((genes.len(), views.len()), (20, 2));
    }
}
