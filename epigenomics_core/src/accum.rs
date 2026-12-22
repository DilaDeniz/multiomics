use ahash::AHashMap;

use biomics_core::{normalize_chrom, BatchAccum};

use crate::cpg::detect_cpg_islands;
use crate::types::{
    ChromMethylation, EpigenomicsOptions, EpigenomicsSummary, MethylationRecord, MethylationRegion, RegionKind,
};

/// Lock-free accumulator for methylation statistics.
///
/// `AHashMap` replaces `std::HashMap` for 3-5× faster hash table operations.
pub struct EpigenomicsAccum {
    pub total_sites: u64,
    pub sum_methylation: f64,
    pub per_chrom: AHashMap<String, ChromMethylation>,
    /// Per-chromosome site list for CpG island detection: (start, end, methylation_pct).
    pub chrom_sites: AHashMap<String, Vec<(u64, u64, f64)>>,
    /// Per-gene methylation values for paradox detection (populated from BED col4 gene names).
    pub gene_sites: AHashMap<String, Vec<f64>>,
    opts: EpigenomicsOptions,
}

impl Default for EpigenomicsAccum {
    #[inline]
    fn default() -> Self {
        Self::with_options(&EpigenomicsOptions::default())
    }
}

impl EpigenomicsAccum {
    pub fn with_options(opts: &EpigenomicsOptions) -> Self {
        Self {
            opts: opts.clone(),
            total_sites: 0,
            sum_methylation: 0.0,
            per_chrom: AHashMap::new(),
            chrom_sites: AHashMap::new(),
            gene_sites: AHashMap::new(),
        }
    }
}

impl BatchAccum for EpigenomicsAccum {
    type Record = MethylationRecord;
    type Summary = EpigenomicsSummary;

    #[inline(always)]
    fn process(&mut self, r: &MethylationRecord) -> anyhow::Result<()> {
        self.total_sites += 1;
        self.sum_methylation += r.methylation;

        let entry = self.per_chrom.entry(r.chrom.clone()).or_default();
        entry.total_sites += 1;
        entry.sum_methylation += r.methylation;

        self.chrom_sites
            .entry(r.chrom.clone())
            .or_default()
            .push((r.start, r.end, r.methylation));

        if let Some(ref gene) = r.gene {
            self.gene_sites
                .entry(gene.clone())
                .or_default()
                .push(r.methylation);
        }

        Ok(())
    }

    #[inline(always)]
    fn merge(&mut self, other: Self) {
        self.total_sites += other.total_sites;
        self.sum_methylation += other.sum_methylation;

        for (chrom, cm) in other.per_chrom {
            let entry = self.per_chrom.entry(chrom).or_default();
            entry.total_sites += cm.total_sites;
            entry.sum_methylation += cm.sum_methylation;
        }

        for (chrom, sites) in other.chrom_sites {
            self.chrom_sites.entry(chrom).or_default().extend(sites);
        }

        for (gene, values) in other.gene_sites {
            self.gene_sites.entry(gene).or_default().extend(values);
        }
    }

    fn finalize(mut self) -> anyhow::Result<EpigenomicsSummary> {
        let global_methylation_pct = if self.total_sites == 0 {
            0.0
        } else {
            self.sum_methylation / self.total_sites as f64
        };

        for cm in self.per_chrom.values_mut() {
            cm.mean_methylation = if cm.total_sites == 0 {
                0.0
            } else {
                cm.sum_methylation / cm.total_sites as f64
            };
        }

        // Sort by position and merge the two strands of each CpG.
        for sites in self.chrom_sites.values_mut() {
            sites.sort_unstable_by_key(|s| s.0);
            merge_strands(sites);
        }
        // Hash-map order would make reports differ between runs.
        let mut chroms: Vec<&String> = self.chrom_sites.keys().collect();
        chroms.sort_unstable();

        let mut cpg_islands = Vec::new();
        let mut hypermethylated = Vec::new();
        let mut hypomethylated = Vec::new();
        for chrom in chroms {
            let sites = &self.chrom_sites[chrom];
            cpg_islands.extend(detect_cpg_islands(
                chrom,
                sites,
                self.opts.cpg_island_min_len,
                self.opts.cpg_island_min_cpoe,
            ));
            hypermethylated.extend(extreme_regions(chrom, sites, RegionKind::Hypermethylated, |m| {
                m > self.opts.hypermeth_threshold
            }));
            hypomethylated.extend(extreme_regions(chrom, sites, RegionKind::Hypomethylated, |m| {
                m < self.opts.hypometh_threshold
            }));
        }

        // Compute mean methylation per gene from accumulated site values.
        let gene_methylation: std::collections::HashMap<String, f64> = self
            .gene_sites
            .into_iter()
            .filter_map(|(gene, values)| {
                if values.is_empty() {
                    None
                } else {
                    let mean = values.iter().sum::<f64>() / values.len() as f64;
                    Some((gene, mean))
                }
            })
            .collect();

        let by_name: AHashMap<&str, &Vec<(u64, u64, f64)>> = self
            .chrom_sites
            .iter()
            .map(|(c, s)| (normalize_chrom(c), s))
            .collect();
        let methylation_age = crate::clock::compute_methylation_age(
            |chrom, pos| {
                let sites = by_name.get(chrom)?;
                // Reads on the minus strand report the G, one base further.
                let i = sites.partition_point(|s| s.0 < pos);
                sites.get(i).filter(|s| s.0 <= pos + 1).map(|s| s.2)
            },
            self.opts.chronological_age,
        );

        Ok(EpigenomicsSummary {
            total_sites: self.total_sites,
            global_methylation_pct,
            per_chrom: self.per_chrom.into_iter().collect(),
            cpg_islands,
            hypermethylated,
            hypomethylated,
            gene_methylation,
            methylation_age,
        })
    }
}

/// Collapse records of the same CpG: the C of the plus strand at `p` and the C
/// of the minus strand at `p + 1`, as reported by strand-specific callers.
/// `sites` must be sorted by start.
fn merge_strands(sites: &mut Vec<(u64, u64, f64)>) {
    let mut n_merged = 1u32;
    sites.dedup_by(|next, kept| {
        if next.0 > kept.0 + 1 {
            n_merged = 1;
            return false;
        }
        n_merged += 1;
        kept.2 += (next.2 - kept.2) / f64::from(n_merged);
        kept.1 = kept.1.max(next.1);
        true
    });
}

/// Sites per window when looking for extreme methylation.
const REGION_WINDOW: usize = 5;
/// Neighbouring sites further apart than this never share a region.
const REGION_MAX_GAP: u64 = 1000;

/// Maximal regions built from overlapping windows of five neighbouring sites
/// whose mean methylation satisfies `extreme`.
fn extreme_regions(
    chrom: &str,
    sites: &[(u64, u64, f64)],
    kind: RegionKind,
    extreme: impl Fn(f64) -> bool,
) -> Vec<MethylationRegion> {
    let mut spans: Vec<(usize, usize)> = Vec::new();
    for (i, w) in sites.windows(REGION_WINDOW).enumerate() {
        let mean = w.iter().map(|s| s.2).sum::<f64>() / REGION_WINDOW as f64;
        if !extreme(mean) || w.windows(2).any(|p| p[1].0 - p[0].0 > REGION_MAX_GAP) {
            continue;
        }
        let end = i + REGION_WINDOW;
        match spans.last_mut() {
            Some(last) if i < last.1 => last.1 = end,
            _ => spans.push((i, end)),
        }
    }
    spans
        .into_iter()
        .map(|(a, b)| {
            let s = &sites[a..b];
            MethylationRegion {
                chrom: chrom.to_string(),
                start: s[0].0,
                end: s[s.len() - 1].1,
                mean_methylation: s.iter().map(|x| x.2).sum::<f64>() / s.len() as f64,
                kind: kind.clone(),
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn strands_of_one_cpg_are_averaged() {
        let mut s = vec![(10, 11, 80.0), (11, 12, 60.0), (20, 21, 5.0), (31, 32, 7.0)];
        merge_strands(&mut s);
        assert_eq!(s, vec![(10, 12, 70.0), (20, 21, 5.0), (31, 32, 7.0)]);
    }

    #[test]
    fn overlapping_windows_form_one_region() {
        let mut s: Vec<(u64, u64, f64)> = (0..20).map(|i| (i * 100, i * 100 + 2, 95.0)).collect();
        // A second block, too far away to be part of the first.
        s.extend((0..5).map(|i| (900_000 + i * 100, 900_002 + i * 100, 90.0)));
        let r = extreme_regions("1", &s, RegionKind::Hypermethylated, |m| m > 80.0);
        assert_eq!(r.len(), 2, "each block is one region, not one per window");
        assert_eq!((r[0].start, r[0].end), (0, 1902));
        assert!((r[1].mean_methylation - 90.0).abs() < 1e-9);
        assert!(extreme_regions("1", &s, RegionKind::Hypomethylated, |m| m < 20.0).is_empty());
    }

    #[test]
    fn isolated_sites_do_not_form_a_region() {
        let s: Vec<(u64, u64, f64)> = (0..5).map(|i| (i * 50_000, i * 50_000 + 2, 95.0)).collect();
        assert!(extreme_regions("1", &s, RegionKind::Hypermethylated, |m| m > 80.0).is_empty());
    }
}
