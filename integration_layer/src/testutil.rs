//! Small summaries for unit tests.

use epigenomics_core::EpigenomicsSummary;
use genomics_core::{GenomicsSummary, VariantRecord};
use transcriptomics_core::{DiffExprResult, GeneStats, TranscriptomicsSummary};

/// One annotated high-quality SNV per listed gene.
pub fn genomics(genes: &[&str]) -> GenomicsSummary {
    let mut s = GenomicsSummary {
        total_variants: genes.len() as u64,
        snp_count: genes.len() as u64,
        titv_ratio: 2.1,
        ..Default::default()
    };
    for (i, g) in genes.iter().enumerate() {
        *s.gene_variant_counts.entry(g.to_string()).or_default() += 1;
        s.high_impact.push(VariantRecord {
            chrom: "1".into(),
            pos: i as u64 + 1,
            ref_allele: "A".into(),
            alt_allele: "G".into(),
            qual: 60.0,
            gene: Some(g.to_string()),
            impact: Some(genomics_core::types::Impact::High),
            ..Default::default()
        });
        if !s.high_impact_genes.iter().any(|x| x == g) {
            s.high_impact_genes.push(g.to_string());
        }
    }
    s.n_high_impact = s.high_impact.len() as u64;
    s
}

pub fn transcriptomics(means: impl IntoIterator<Item = (String, f64)>) -> TranscriptomicsSummary {
    let mut s = TranscriptomicsSummary { sample_count: 1, ..Default::default() };
    for (gene, mean) in means {
        s.total_genes += 1;
        if mean >= 1.0 {
            s.expressed_genes += 1;
        } else {
            s.low_expression_genes.push(gene.clone());
        }
        s.gene_stats.insert(gene, GeneStats { mean, std: 0.0, max: mean });
    }
    s
}

pub fn epigenomics(genes: impl IntoIterator<Item = (String, f64)>) -> EpigenomicsSummary {
    let gene_methylation: std::collections::HashMap<String, f64> = genes.into_iter().collect();
    EpigenomicsSummary {
        total_sites: gene_methylation.len() as u64,
        global_methylation_pct: 70.0,
        gene_methylation,
        ..Default::default()
    }
}

pub fn de(gene: &str, log2_fold_change: f64, padj: f64) -> DiffExprResult {
    DiffExprResult {
        gene_id: gene.into(),
        log2_fold_change,
        mean_s1: 10.0,
        mean_s2: 10.0 * log2_fold_change.exp2(),
        p_value: padj,
        padj,
    }
}
