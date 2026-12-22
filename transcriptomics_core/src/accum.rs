use ahash::AHashMap;

use biomics_core::BatchAccum;

use crate::types::{GeneRecord, GeneStats, TranscriptomicsOptions, TranscriptomicsSummary};

/// Lock-free accumulator for gene expression statistics.
///
/// Each worker sums the rows of a gene per sample; `finalize` averages repeated
/// rows and derives the statistics *across samples*.
pub struct TranscriptomicsAccum {
    /// Per gene: per-sample sums and the number of rows behind them.
    genes: AHashMap<String, (Vec<f64>, u64)>,
    sample_count: usize,
    expressed_tpm: f64,
    top_n_expressed: usize,
}

impl Default for TranscriptomicsAccum {
    #[inline]
    fn default() -> Self {
        Self::with_options(&TranscriptomicsOptions::default())
    }
}

impl TranscriptomicsAccum {
    pub fn with_options(opts: &TranscriptomicsOptions) -> Self {
        Self {
            genes: AHashMap::new(),
            sample_count: 0,
            expressed_tpm: opts.expressed_tpm,
            top_n_expressed: opts.top_n_expressed,
        }
    }

    fn add(&mut self, gene: &str, values: &[f64], rows: u64) {
        self.sample_count = self.sample_count.max(values.len());
        if let Some((sums, n)) = self.genes.get_mut(gene) {
            for (s, v) in sums.iter_mut().zip(values) {
                *s += v;
            }
            *n += rows;
        } else {
            self.genes.insert(gene.to_string(), (values.to_vec(), rows));
        }
    }
}

impl BatchAccum for TranscriptomicsAccum {
    type Record = GeneRecord;
    type Summary = TranscriptomicsSummary;

    #[inline(always)]
    fn process(&mut self, r: &GeneRecord) -> anyhow::Result<()> {
        self.add(&r.gene_id, &r.samples, 1);
        Ok(())
    }

    fn merge(&mut self, other: Self) {
        for (gene, (sums, n)) in other.genes {
            self.add(&gene, &sums, n);
        }
    }

    fn finalize(self) -> anyhow::Result<TranscriptomicsSummary> {
        let total_genes = self.genes.len() as u64;
        let mut gene_stats = std::collections::HashMap::with_capacity(self.genes.len());
        let mut expressed_genes = 0u64;
        let mut low_expression_genes = Vec::new();
        let mut mean_by_gene: Vec<(String, f64)> = Vec::with_capacity(self.genes.len());

        for (gene, (sums, rows)) in self.genes {
            let values: Vec<f64> = sums.iter().map(|s| s / rows as f64).collect();
            let n = values.len() as f64;
            let mean = if values.is_empty() { 0.0 } else { values.iter().sum::<f64>() / n };
            let std = if values.len() < 2 {
                0.0
            } else {
                (values.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (n - 1.0)).sqrt()
            };
            let max = values.iter().copied().fold(0.0, f64::max);

            if mean >= self.expressed_tpm {
                expressed_genes += 1;
            } else {
                low_expression_genes.push(gene.clone());
            }
            gene_stats.insert(gene.clone(), GeneStats { mean, std, max });
            mean_by_gene.push((gene, mean));
        }

        // Ties broken by name so that reports are identical between runs.
        mean_by_gene.sort_unstable_by(|a, b| b.1.total_cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
        mean_by_gene.truncate(self.top_n_expressed);
        low_expression_genes.sort_unstable();

        Ok(TranscriptomicsSummary {
            total_genes,
            expressed_genes,
            low_expression_genes,
            gene_stats,
            top_100_expressed: mean_by_gene,
            sample_count: self.sample_count,
            ..TranscriptomicsSummary::default()
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(g: &str, v: &[f64]) -> GeneRecord {
        GeneRecord { gene_id: g.into(), samples: v.to_vec() }
    }

    #[test]
    fn std_is_the_variation_between_samples() {
        let mut a = TranscriptomicsAccum::default();
        a.process(&rec("A", &[2.0, 4.0, 6.0])).unwrap();
        let s = a.finalize().unwrap();
        assert!((s.gene_stats["A"].std - 2.0).abs() < 1e-12);
        assert_eq!((s.gene_stats["A"].mean, s.gene_stats["A"].max), (4.0, 6.0));
    }

    #[test]
    fn repeated_rows_are_averaged_across_threads() {
        let mut a = TranscriptomicsAccum::default();
        let mut b = TranscriptomicsAccum::default();
        a.process(&rec("A", &[2.0, 4.0])).unwrap();
        b.process(&rec("A", &[4.0, 8.0])).unwrap();
        b.process(&rec("B", &[0.0, 0.0])).unwrap();
        a.merge(b);
        let s = a.finalize().unwrap();
        assert_eq!((s.total_genes, s.expressed_genes), (2, 1));
        assert_eq!(s.gene_stats["A"].mean, 4.5);
        assert_eq!(s.low_expression_genes, ["B"]);
    }
}
