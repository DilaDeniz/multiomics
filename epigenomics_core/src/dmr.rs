//! Differentially methylated regions between two samples.
//!
//! The genome is cut into fixed windows, chosen without looking at the
//! difference, so that the p-values stay valid. In each window the methylation
//! differences of the cytosines measured in both samples are tested against 0
//! with a moderated paired t-test: the variance of a window is shrunk towards
//! the average of all windows, as in limma (Smyth 2004), because a few cytosines
//! alone estimate it badly. Adjacent significant windows with the same
//! direction are then joined.
//!
//! One sample per group says nothing about variation between individuals. The
//! p-values describe how consistent the change is along the window.

use std::collections::BTreeMap;

use biomics_core::statistics::t_pvalue;
use biomics_core::{benjamini_hochberg, normalize_chrom};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};

use crate::types::MethylationRecord;

/// Weight of the average variance, in degrees of freedom.
const PRIOR_DF: f64 = 4.0;

/// Methylation by position, without the rest of the record. A few times
/// smaller than the records, which matters for whole genomes.
#[derive(Debug, Clone, Default)]
pub struct SiteMethylation {
    /// Normalised chromosome → (position, percent), sorted, unique.
    by_chrom: BTreeMap<String, Vec<(u64, f32)>>,
    /// Name used in the file for each normalised chromosome.
    names: BTreeMap<String, String>,
    /// Gene names of the file: (position, name), sorted by position.
    genes: BTreeMap<String, Vec<(u64, String)>>,
}

impl SiteMethylation {
    pub fn from_records(records: &[MethylationRecord]) -> Self {
        let mut out = Self::default();
        for r in records {
            let chrom = normalize_chrom(&r.chrom);
            if !out.by_chrom.contains_key(chrom) {
                out.by_chrom.insert(chrom.to_string(), Vec::new());
                out.names.insert(chrom.to_string(), r.chrom.clone());
            }
            if let Some(list) = out.by_chrom.get_mut(chrom) {
                list.push((r.start, r.methylation as f32));
            }
            if let Some(gene) = &r.gene {
                out.genes.entry(chrom.to_string()).or_default().push((r.start, gene.clone()));
            }
        }
        out.by_chrom.values_mut().for_each(|v| {
            v.sort_by_key(|s| s.0);
            v.dedup_by_key(|s| s.0);
        });
        out.genes.values_mut().for_each(|v| v.sort());
        out
    }
}

#[derive(Debug, Clone)]
pub struct DmrOptions {
    /// Window width in bases.
    pub window_bp: u64,
    /// Cytosines measured in both samples that a window needs.
    pub min_sites: usize,
    /// Smallest mean difference, in percentage points.
    pub min_delta: f64,
    /// Largest Benjamini-Hochberg adjusted p-value.
    pub max_padj: f64,
}

impl Default for DmrOptions {
    fn default() -> Self {
        Self { window_bp: 1000, min_sites: 5, min_delta: 15.0, max_padj: 0.05 }
    }
}

/// A differentially methylated region; 0-based, half-open.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Dmr {
    pub chrom: String,
    pub start: u64,
    pub end: u64,
    pub n_sites: usize,
    pub case_mean: f64,
    pub control_mean: f64,
    /// case − control, in percentage points.
    pub delta: f64,
    /// Largest adjusted p-value of the joined windows.
    pub padj: f64,
    /// Genes that the case file names inside the region.
    pub genes: Vec<String>,
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct DmrSummary {
    /// Cytosines measured in both samples.
    pub shared_sites: u64,
    pub tested_windows: u64,
    pub n_hyper: u64,
    pub n_hypo: u64,
    /// Total length of the regions.
    pub total_bp: u64,
    /// Largest difference first.
    #[serde(skip)]
    pub regions: Vec<Dmr>,
}

struct Window {
    index: u64,
    start: u64,
    end: u64,
    n: usize,
    case_sum: f64,
    control_sum: f64,
    /// Sum of squared deviations of the differences from their mean.
    ss: f64,
}

impl Window {
    fn delta(&self) -> f64 {
        (self.case_sum - self.control_sum) / self.n as f64
    }
}

/// Windows of one chromosome, and the number of cytosines in both lists.
fn windows(case: &[(u64, f32)], control: &[(u64, f32)], opts: &DmrOptions) -> (u64, Vec<Window>) {
    let mut shared: Vec<(u64, f64, f64)> = Vec::with_capacity(case.len().min(control.len()));
    let mut j = 0;
    for &(pos, a) in case {
        while control.get(j).is_some_and(|c| c.0 < pos) {
            j += 1;
        }
        if let Some(&(_, b)) = control.get(j).filter(|c| c.0 == pos) {
            shared.push((pos, f64::from(a), f64::from(b)));
        }
    }
    let out = shared
        .chunk_by(|x, y| x.0 / opts.window_bp == y.0 / opts.window_bp)
        .filter(|c| c.len() >= opts.min_sites.max(2))
        .map(|c| {
            let (case_sum, control_sum) = c.iter().fold((0.0, 0.0), |s, x| (s.0 + x.1, s.1 + x.2));
            let mean = (case_sum - control_sum) / c.len() as f64;
            Window {
                index: c[0].0 / opts.window_bp,
                start: c[0].0,
                end: c[c.len() - 1].0 + 1,
                n: c.len(),
                case_sum,
                control_sum,
                ss: c.iter().map(|x| (x.1 - x.2 - mean).powi(2)).sum(),
            }
        })
        .collect();
    (shared.len() as u64, out)
}

/// Find the regions whose methylation differs between `case` and `control`.
pub fn find_dmrs(case: &SiteMethylation, control: &SiteMethylation, opts: &DmrOptions) -> DmrSummary {
    let opts = &DmrOptions { window_bp: opts.window_bp.max(1), ..opts.clone() };
    let per_chrom: Vec<(&String, u64, Vec<Window>)> = case
        .by_chrom
        .par_iter()
        .filter_map(|(chrom, sites)| {
            let (shared, list) = windows(sites, control.by_chrom.get(chrom)?, opts);
            Some((chrom, shared, list))
        })
        .collect();

    let all = || per_chrom.iter().flat_map(|c| &c.2);
    let df: f64 = all().map(|w| (w.n - 1) as f64).sum();
    // Pooled variance; the floor stands for the rounding of percentages.
    let prior = (all().map(|w| w.ss).sum::<f64>() / df.max(1.0)).max(1.0);
    let p: Vec<f64> = all()
        .map(|w| {
            let df = (w.n - 1) as f64 + PRIOR_DF;
            let variance = (w.ss + PRIOR_DF * prior) / df;
            t_pvalue(w.delta() / (variance / w.n as f64).sqrt(), df)
        })
        .collect();
    let padj = benjamini_hochberg(&p);

    let mut out = DmrSummary {
        shared_sites: per_chrom.iter().map(|c| c.1).sum(),
        tested_windows: p.len() as u64,
        ..Default::default()
    };
    let mut padj = padj.into_iter();
    for (chrom, _, list) in &per_chrom {
        let mut last_index = None;
        for (w, q) in list.iter().zip(padj.by_ref()) {
            let delta = w.delta();
            if q > opts.max_padj || delta.abs() < opts.min_delta {
                continue;
            }
            let adjacent = last_index == Some(w.index.wrapping_sub(1));
            last_index = Some(w.index);
            // The means hold sums until the region is complete.
            match out.regions.last_mut() {
                Some(r) if adjacent && r.delta.signum() == delta.signum() => {
                    r.end = w.end;
                    r.n_sites += w.n;
                    r.case_mean += w.case_sum;
                    r.control_mean += w.control_sum;
                    r.padj = r.padj.max(q);
                }
                _ => out.regions.push(Dmr {
                    chrom: chrom.to_string(),
                    start: w.start,
                    end: w.end,
                    n_sites: w.n,
                    case_mean: w.case_sum,
                    control_mean: w.control_sum,
                    delta,
                    padj: q,
                    genes: Vec::new(),
                }),
            }
        }
    }
    for r in &mut out.regions {
        r.case_mean /= r.n_sites as f64;
        r.control_mean /= r.n_sites as f64;
        r.delta = r.case_mean - r.control_mean;
        if let Some(genes) = case.genes.get(&r.chrom) {
            let from = genes.partition_point(|g| g.0 < r.start);
            r.genes = genes[from..].iter().take_while(|g| g.0 < r.end).map(|g| g.1.clone()).collect();
            r.genes.sort_unstable();
            r.genes.dedup();
        }
        r.chrom.clone_from(&case.names[&r.chrom]);
        out.total_bp += r.end - r.start;
        *(if r.delta > 0.0 { &mut out.n_hyper } else { &mut out.n_hypo }) += 1;
    }
    out.regions.sort_by(|a, b| {
        (b.delta.abs().total_cmp(&a.delta.abs()))
            .then_with(|| a.chrom.cmp(&b.chrom))
            .then(a.start.cmp(&b.start))
    });
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Uniform random numbers in [0, 1).
    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> f64 {
            self.0 = self.0.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
            (self.0 >> 33) as f64 / (1u64 << 31) as f64
        }
        /// Percentage seen in `depth` reads of a cytosine methylated at `p`.
        fn reads(&mut self, p: f64, depth: usize) -> f64 {
            (0..depth).filter(|_| self.next() < p).count() as f64 / depth as f64 * 100.0
        }
    }

    fn record(chrom: &str, start: u64, methylation: f64, gene: Option<&str>) -> MethylationRecord {
        MethylationRecord { chrom: chrom.into(), start, end: start + 1, methylation, gene: gene.map(Into::into) }
    }

    /// 2000 windows with 10 CpGs at 15 reads; `shift` changes the case.
    fn pair(shift: impl Fn(u64) -> f64) -> (SiteMethylation, SiteMethylation) {
        let mut rng = Rng(7);
        let (mut a, mut b) = (Vec::new(), Vec::new());
        for w in 0..2000u64 {
            let level = 0.1 + 0.8 * rng.next();
            for i in 0..10 {
                let pos = w * 1000 + i * 90;
                let p = (level + shift(w)).clamp(0.0, 1.0);
                a.push(record("chr1", pos, rng.reads(p, 15), (w == 500).then_some("MGMT")));
                b.push(record("1", pos, rng.reads(level, 15), None));
            }
        }
        (SiteMethylation::from_records(&a), SiteMethylation::from_records(&b))
    }

    #[test]
    fn equal_samples_have_no_regions() {
        let (a, b) = pair(|_| 0.0);
        let d = find_dmrs(&a, &b, &DmrOptions { min_delta: 0.0, ..Default::default() });
        assert_eq!((d.shared_sites, d.tested_windows), (20_000, 2000));
        assert!(d.regions.len() <= 2, "{} false regions", d.regions.len());
    }

    #[test]
    fn planted_regions_are_found_joined_and_named() {
        // Three windows gain 60 points where there is room, 50 single ones lose.
        let shift = |w: u64| match w {
            500..=502 => 0.9,
            w if w >= 1000 && w % 20 == 0 => -0.9,
            _ => 0.0,
        };
        let (a, b) = pair(shift);
        let d = find_dmrs(&a, &b, &DmrOptions::default());
        let hyper: Vec<_> = d.regions.iter().filter(|r| r.delta > 0.0).collect();
        assert_eq!(hyper.len(), 1);
        assert_eq!((hyper[0].start, hyper[0].end, hyper[0].n_sites), (500_000, 502_811, 30));
        assert_eq!((hyper[0].chrom.as_str(), &hyper[0].genes[..]), ("chr1", &["MGMT".to_string()][..]));
        assert!((hyper[0].delta - (hyper[0].case_mean - hyper[0].control_mean)).abs() < 1e-9);
        let wrong = d.regions.iter().filter(|r| r.delta < 0.0 && shift(r.start / 1000) == 0.0).count();
        assert!(d.n_hypo >= 45 && wrong <= 3, "{} found, {wrong} wrong", d.n_hypo);
    }

    #[test]
    fn opposite_neighbours_and_gaps_are_not_joined() {
        let mut a = Vec::new();
        let mut b = Vec::new();
        for (w, x, y) in [(0, 90.0, 10.0), (1, 10.0, 90.0), (3, 10.0, 90.0)] {
            for i in 0..8 {
                a.push(record("chr2", w * 1000 + i * 50, x, None));
                b.push(record("chr2", w * 1000 + i * 50, y, None));
            }
        }
        // Too few shared cytosines, and a chromosome without a control.
        a.push(record("chr2", 9000, 0.0, None));
        b.push(record("chr2", 9000, 100.0, None));
        a.push(record("chr3", 1, 0.0, None));
        let d = find_dmrs(
            &SiteMethylation::from_records(&a),
            &SiteMethylation::from_records(&b),
            &DmrOptions::default(),
        );
        assert_eq!((d.n_hyper, d.n_hypo, d.tested_windows, d.shared_sites), (1, 2, 3, 25));
        assert_eq!(find_dmrs(&Default::default(), &Default::default(), &DmrOptions::default()).tested_windows, 0);
    }
}
