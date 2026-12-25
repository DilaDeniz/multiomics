use ahash::AHashMap;

use biomics_core::{BatchAccum, HyperLogLog};

use crate::cancer::{compute_hrd_score, compute_msi, detect_kataegis, detect_loh};
use crate::types::{ChromDensity, GenomicsOptions, GenomicsSummary, TiTvClass, VariantRecord};

/// Compact position key: FNV-1a hash of (chrom, pos).
///
/// Using `AHashSet<u64>` instead of `AHashSet<(String, u64)>` eliminates one
/// String heap-allocation per variant during the parallel fold.
#[inline(always)]
fn position_key(chrom: &str, pos: u64) -> u64 {
    // FNV-1a over chrom bytes, then mix pos
    let mut h: u64 = 14_695_981_039_346_656_037;
    for b in chrom.bytes() {
        h ^= b as u64;
        h = h.wrapping_mul(1_099_511_628_211);
    }
    h ^= pos;
    h = h.wrapping_mul(1_099_511_628_211);
    h ^ (h >> 17)
}

/// Lock-free accumulator for genomic variant statistics.
///
/// Each rayon worker holds an independent instance; `merge` is called once
/// per worker at finalization. No shared mutable state during `process`.
pub struct GenomicsAccum {
    pub total: u64,
    pub snps: u64,
    pub indels: u64,
    pub transitions: u64,
    pub transversions: u64,
    pub per_chrom: AHashMap<String, ChromDensity>,
    /// 20-bin allele frequency histogram over [0.0, 1.0).
    pub af_histogram: [u64; 20],
    /// HyperLogLog cardinality sketch — 16 KB fixed, ~0.81 % error.
    /// Replaces AHashSet<u64> which grew O(n) and consumed hundreds of MB on WGS.
    pub positions: HyperLogLog,
    /// Full variant list (all variants, not just high-impact) for cancer analyses.
    pub all_variants: Vec<VariantRecord>,
    high_impact_qual: f32,
    min_af: f64,
    max_high_impact: usize,
}

impl Default for GenomicsAccum {
    #[inline]
    fn default() -> Self {
        Self::with_options(&GenomicsOptions::default())
    }
}

impl GenomicsAccum {
    pub fn with_options(opts: &GenomicsOptions) -> Self {
        Self {
            high_impact_qual: opts.high_impact_qual as f32,
            min_af: opts.min_af,
            max_high_impact: opts.max_high_impact,
            total: 0,
            snps: 0,
            indels: 0,
            transitions: 0,
            transversions: 0,
            per_chrom: AHashMap::new(),
            af_histogram: [0u64; 20],
            positions: HyperLogLog::new(),
            all_variants: Vec::new(),
        }
    }
}

impl BatchAccum for GenomicsAccum {
    type Record = VariantRecord;
    type Summary = GenomicsSummary;

    #[inline(always)]
    fn process(&mut self, r: &VariantRecord) -> anyhow::Result<()> {
        self.total += 1;

        let entry = self.per_chrom.entry(r.chrom.clone()).or_default();
        entry.total += 1;

        match r.titv {
            TiTvClass::Transition => {
                self.snps += 1;
                self.transitions += 1;
                entry.snps += 1;
            }
            TiTvClass::Transversion => {
                self.snps += 1;
                self.transversions += 1;
                entry.snps += 1;
            }
            TiTvClass::Indel => {
                self.indels += 1;
                entry.indels += 1;
            }
            TiTvClass::Other => {}
        }

        self.all_variants.push(r.clone());

        if let Some(af) = r.af.filter(|&af| af as f64 >= self.min_af) {
            let bin = biomics_core::stats::histogram_bin(af as f64, 0.0, 1.0, 20);
            self.af_histogram[bin] += 1;
        }

        self.positions.insert_hashed(position_key(&r.chrom, r.pos));

        Ok(())
    }

    #[inline(always)]
    fn merge(&mut self, other: Self) {
        self.total += other.total;
        self.snps += other.snps;
        self.indels += other.indels;
        self.transitions += other.transitions;
        self.transversions += other.transversions;

        for (chrom, density) in other.per_chrom {
            let entry = self.per_chrom.entry(chrom).or_default();
            entry.total += density.total;
            entry.snps += density.snps;
            entry.indels += density.indels;
        }

        self.all_variants.extend(other.all_variants);

        for (i, count) in other.af_histogram.iter().enumerate() {
            self.af_histogram[i] += count;
        }

        self.positions.merge(&other.positions);
    }

    fn finalize(self) -> anyhow::Result<GenomicsSummary> {
        let titv_ratio = if self.transversions == 0 {
            0.0
        } else {
            self.transitions as f64 / self.transversions as f64
        };

        // Selected by reference, so that an unannotated whole genome (where every
        // confident call qualifies) is not held in memory twice.
        let mut gene_variant_counts: std::collections::HashMap<String, u64> = Default::default();
        let mut selected: Vec<&VariantRecord> = Vec::new();
        for v in &self.all_variants {
            if let Some(gene) = &v.gene {
                match gene_variant_counts.get_mut(gene) {
                    Some(n) => *n += 1,
                    None => {
                        gene_variant_counts.insert(gene.clone(), 1);
                    }
                }
            }
            if v.is_high_impact(self.high_impact_qual) {
                selected.push(v);
            }
        }
        let mut high_impact_genes: Vec<String> =
            selected.iter().filter_map(|v| v.gene.as_ref()).cloned().collect();
        high_impact_genes.sort_unstable();
        high_impact_genes.dedup();

        let n_high_impact = selected.len() as u64;
        if selected.len() > self.max_high_impact {
            selected.sort_by(|a, b| b.qual.total_cmp(&a.qual));
            selected.truncate(self.max_high_impact);
        }
        let high_impact = selected.into_iter().cloned().collect();

        // Cancer analyses run on the full variant set
        let kataegis_loci = detect_kataegis(&self.all_variants);
        let hrd = Some(compute_hrd_score(&self.all_variants));
        let loh_chromosomes = detect_loh(&self.all_variants);
        let msi = Some(compute_msi(&self.all_variants));
        let cosmic_signatures = Some(crate::cosmic::compute_mutational_signatures(&self.all_variants));

        let sample_qc = crate::sample_qc::sample_qc(&self.all_variants);

        Ok(GenomicsSummary {
            total_variants: self.total,
            snp_count: self.snps,
            indel_count: self.indels,
            titv_ratio,
            per_chrom: self.per_chrom.into_iter().collect(),
            high_impact,
            n_high_impact,
            gene_variant_counts,
            af_histogram: self.af_histogram.to_vec(),
            unique_positions: self.positions.cardinality(),
            high_impact_genes,
            tumor_purity: None,
            kataegis_loci,
            hrd,
            loh_chromosomes,
            tmb: None, // filled in by runner.rs after context detection
            msi,
            cosmic_signatures,
            prs_scores: Vec::new(), // filled in when PGS scoring files are supplied
            all_variants: self.all_variants,
            n_filtered: 0,
            n_non_variant: 0,
            sample: None,
            n_off_target: 0,
            target_bp: None,
            sample_qc,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn genes_are_counted_and_the_high_impact_cap_keeps_the_best() {
        let opts = GenomicsOptions { max_high_impact: 2, ..Default::default() };
        let mut a = GenomicsAccum::with_options(&opts);
        for (pos, qual, gene) in [(1, 10.0, "A"), (2, 40.0, "A"), (3, 90.0, "B"), (4, 60.0, "C")] {
            a.process(&VariantRecord {
                chrom: "1".into(),
                pos,
                qual,
                gene: Some(gene.into()),
                ref_allele: "A".into(),
                alt_allele: "G".into(),
                ..Default::default()
            })
            .unwrap();
        }
        let s = a.finalize().unwrap();
        assert_eq!((s.gene_variant_counts["A"], s.gene_variant_counts["B"]), (2, 1));
        assert_eq!((s.n_high_impact, s.high_impact.len()), (3, 2));
        assert_eq!(s.high_impact[0].qual, 90.0);
        assert_eq!(s.high_impact_genes, ["A", "B", "C"]);
    }
}
