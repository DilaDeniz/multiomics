//! Doublet detection.
//!
//! The scores are those of Scrublet (Wolock, Lopez & Klein 2019, Cell Systems
//! 8:281): doublets are simulated by adding the counts of random pairs of
//! cells, and a cell whose neighbours are mostly simulated doublets is probably
//! one itself. Two cells of the same type look like one large cell and cannot
//! be recognised.
//!
//! The threshold follows the idea of scDblFinder (Germain et al. 2021,
//! F1000Research 10:979): it separates simulated doublets of two clusters from
//! the cells, given the expected number of doublets. Scrublet looks for a dip
//! in the scores of the simulated doublets instead, which is often absent.

use ndarray::Array2;
use rayon::prelude::*;

use crate::clustering::leiden_cluster;
use crate::graph::build_knn_graph;
use crate::io::mex::CsrMatrix;
use crate::truncated_pca;

/// Fewer cells give no usable neighbourhoods.
pub const MIN_CELLS: usize = 100;

/// Simulated doublets scored to find the threshold.
const MAX_SCORED_SIMULATIONS: usize = 4000;

/// Calling 1 % of the cells too many weighs as much as missing 5 % of the
/// doublets, because single cells are far more common.
const FALSE_CALL_WEIGHT: f64 = 5.0;

/// Weighted error above which the doublets count as not separable. Calling
/// nothing has an error of 1.
const MAX_ERROR: f64 = 0.75;

#[derive(Debug, Clone)]
pub struct DoubletOptions {
    /// Fraction of doublets expected. `None` assumes 0.8 % per 1000 cells, the
    /// rate that 10x Genomics states for its 3' kits.
    pub expected_rate: Option<f64>,
    /// Simulated doublets per cell; at most `max_simulated` in total.
    pub simulated_per_cell: f64,
    pub max_simulated: usize,
    pub n_pca: usize,
}

impl Default for DoubletOptions {
    fn default() -> Self {
        Self { expected_rate: None, simulated_per_cell: 2.0, max_simulated: 20_000, n_pca: 30 }
    }
}

/// Doublet probability and call of every cell.
#[derive(Debug, Clone)]
pub struct DoubletScores {
    /// Probability-like score in [0, 1] per cell.
    pub scores: Vec<f32>,
    /// Score from which a cell is called a doublet. `None` when the simulated
    /// doublets do not separate from the cells; then no cell is called.
    pub threshold: Option<f32>,
    pub is_doublet: Vec<bool>,
    pub expected_rate: f64,
    /// Fraction of the simulated doublets that reach the threshold: how many of the
    /// real ones can be recognised at all.
    pub detectable_fraction: f64,
}

/// Score every cell of `cells`, using the counts of the genes in `genes`.
///
/// Returns `None` with fewer than [`MIN_CELLS`] cells or without genes. Every
/// cell needs at least one count.
pub fn detect_doublets(cells: &CsrMatrix, genes: &[usize], opts: &DoubletOptions) -> Option<DoubletScores> {
    let (n, g) = (cells.n_cols, genes.len());
    if n < MIN_CELLS || g == 0 {
        return None;
    }
    let mut totals = vec![0f32; n];
    cells.indices.iter().zip(&cells.data).for_each(|(&c, &v)| totals[c as usize] += v as f32);
    let mut counts = vec![0f32; n * g];
    for (j, &gene) in genes.iter().enumerate() {
        cells.row(gene).for_each(|(c, v)| counts[c as usize * g + j] = v as f32);
    }
    let mut sorted = totals.clone();
    sorted.sort_by(f32::total_cmp);
    let scale = sorted[n / 2];
    let row = |i: usize| &counts[i * g..(i + 1) * g];

    // Log-normalised cells, standardised per gene.
    let mut data = Array2::<f32>::zeros((n, g));
    for (i, mut out) in data.rows_mut().into_iter().enumerate() {
        out.iter_mut().zip(row(i)).for_each(|(o, c)| *o = (c / totals[i] * scale).ln_1p());
    }
    let mean: Vec<f32> = data.columns().into_iter().map(|c| c.sum() / n as f32).collect();
    let sd: Vec<f32> = data
        .columns()
        .into_iter()
        .zip(&mean)
        .map(|(c, m)| (c.iter().map(|v| (v - m).powi(2)).sum::<f32>() / n as f32).sqrt())
        .collect();
    let standardise = |v: f32, j: usize| if sd[j] > 0.0 { ((v - mean[j]) / sd[j]).clamp(-10.0, 10.0) } else { 0.0 };
    data.indexed_iter_mut().for_each(|((_, j), v)| *v = standardise(*v, j));

    // Principal components of the cells; the loadings place the doublets.
    let k = opts.n_pca.min(n - 1).min(g);
    let scores_pca = truncated_pca(&data, k);
    let mut loadings = data.t().dot(&scores_pca);
    for (mut l, s) in loadings.columns_mut().into_iter().zip(scores_pca.columns()) {
        let norm: f32 = s.iter().map(|v| v * v).sum();
        l.mapv_inplace(|v| if norm > 0.0 { v / norm } else { 0.0 });
    }
    let n_sim = ((n as f64 * opts.simulated_per_cell) as usize).clamp(1, opts.max_simulated.max(1));
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let mut random = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        ((state >> 32) as usize * n) >> 32
    };
    let pairs: Vec<(usize, usize)> = (0..n_sim).map(|_| (random(), random())).collect();
    let project = |x: &[f32]| -> Vec<f32> {
        let mut out = vec![0f32; k];
        for (v, l) in x.iter().zip(loadings.rows()) {
            out.iter_mut().zip(l).for_each(|(o, l)| *o += v * l);
        }
        out
    };
    let mut points: Vec<f32> = (0..n)
        .into_par_iter()
        .flat_map_iter(|i| project(&data.row(i).to_vec()))
        .collect();
    points.par_extend(pairs.par_iter().flat_map_iter(|&(a, b)| {
        let total = totals[a] + totals[b];
        let x: Vec<f32> = (row(a).iter().zip(row(b)).enumerate())
            .map(|(j, (x, y))| standardise(((x + y) / total * scale).ln_1p(), j))
            .collect();
        project(&x)
    }));

    // Neighbours grow with the number of simulated doublets per cell.
    let ratio = n_sim as f64 / n as f64;
    let expected = opts.expected_rate.unwrap_or(0.008 * n as f64 / 1000.0).clamp(0.001, 0.5);
    let k_nn = ((0.5 * (n as f64).sqrt() * (1.0 + ratio)).round() as usize).clamp(1, n + n_sim - 1);
    // Fraction of simulated doublets among the neighbours, with a flat prior.
    let fraction = |i: usize| -> f64 {
        let own = &points[i * k..(i + 1) * k];
        let mut near: Vec<(f32, bool)> = points
            .chunks_exact(k)
            .enumerate()
            .filter(|(j, _)| *j != i)
            .map(|(j, p)| (own.iter().zip(p).map(|(a, b)| (a - b) * (a - b)).sum(), j >= n))
            .collect();
        near.select_nth_unstable_by(k_nn - 1, |a, b| a.0.total_cmp(&b.0));
        let simulated = near[..k_nn].iter().filter(|x| x.1).count();
        (simulated as f64 + 1.0) / (k_nn as f64 + 2.0)
    };
    // Posterior probability; it rises with the fraction.
    let posterior = |q: f64| {
        (q * expected / ratio / (1.0 - expected - q * (1.0 - expected - expected / ratio))) as f32
    };
    let fractions: Vec<f64> = (0..n).into_par_iter().map(fraction).collect();
    let scores: Vec<f32> = fractions.iter().map(|&q| posterior(q)).collect();
    // The pairs are random, so the first ones are a random sample.
    let simulated: Vec<f64> =
        (n..n + n_sim.min(MAX_SCORED_SIMULATIONS)).into_par_iter().map(fraction).collect();

    let clusters = leiden_cluster(&build_knn_graph(&scores_pca, 15), 1.0);
    let mixed: Vec<f64> = (simulated.iter().zip(&pairs))
        .filter(|(_, &(a, b))| clusters[a] != clusters[b])
        .map(|(q, _)| *q)
        .collect();
    let mut sizes = vec![0f64; n];
    clusters.iter().for_each(|&c| sizes[c as usize] += 1.0 / n as f64);
    let recognisable = expected * (1.0 - sizes.iter().map(|f| f * f).sum::<f64>());
    let threshold = separate(&mixed, &fractions, recognisable).map(posterior);
    let is_doublet: Vec<bool> = scores.iter().map(|&s| threshold.is_some_and(|t| s >= t)).collect();
    let above = simulated.iter().filter(|&&q| threshold.is_some_and(|t| posterior(q) >= t)).count();
    Some(DoubletScores {
        scores,
        threshold,
        is_doublet,
        expected_rate: expected,
        detectable_fraction: above as f64 / simulated.len() as f64,
    })
}

/// Value that best separates the simulated doublets (at or above it) from the
/// cells, of which the fraction `expected` may lie above it for free. `None`
/// when the two overlap too much.
fn separate(doublets: &[f64], cells: &[f64], expected: f64) -> Option<f64> {
    if doublets.is_empty() {
        return None;
    }
    let sorted = |v: &[f64]| {
        let mut v = v.to_vec();
        v.sort_by(f64::total_cmp);
        v
    };
    let (doublets, cells) = (sorted(doublets), sorted(cells));
    let below = |v: &[f64], t: f64| v.partition_point(|x| *x < t) as f64 / v.len() as f64;
    let mut candidates = doublets.clone();
    candidates.dedup();
    candidates
        .into_iter()
        .map(|t| {
            let excess = (1.0 - below(&cells, t) - expected).max(0.0);
            (below(&doublets, t) + FALSE_CALL_WEIGHT * excess, t)
        })
        .min_by(|a, b| a.0.total_cmp(&b.0))
        .filter(|best| best.0 <= MAX_ERROR)
        .map(|best| best.1)
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> f64 {
            self.0 = self.0.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
            (self.0 >> 33) as f64 / (1u64 << 31) as f64
        }
        fn poisson(&mut self, mean: f64) -> u32 {
            let (limit, mut p, mut n) = ((-mean).exp(), self.next(), 0);
            while p > limit {
                p *= self.next();
                n += 1;
            }
            n
        }
    }

    /// `n` cells of `types` types; the last `doublets` are sums of two cells.
    /// Returns the matrix and whether each cell mixes two types.
    fn library(n: usize, types: usize, doublets: usize) -> (CsrMatrix, Vec<bool>) {
        const GENES: usize = 300;
        let mut rng = Rng(3);
        let mut mixed = vec![false; n];
        let mut dense = vec![0u32; GENES * n];
        for c in 0..n {
            for _ in 0..if c >= n - doublets { 2 } else { 1 } {
                let kind = (rng.next() * types as f64) as usize;
                let depth = 0.6 + 0.8 * rng.next();
                for g in 0..GENES {
                    // Thirty marker genes per type.
                    let mean = if g / 30 == kind { 6.0 } else { 0.5 };
                    dense[g * n + c] += rng.poisson(mean * depth);
                }
            }
        }
        // A cell mixes two types when two marker blocks are high.
        for c in 0..n {
            let high = (0..types)
                .filter(|t| (t * 30..(t + 1) * 30).map(|g| dense[g * n + c]).sum::<u32>() > 80)
                .count();
            mixed[c] = c >= n - doublets && high == 2;
        }
        let (mut indptr, mut indices, mut data) = (vec![0u32], Vec::new(), Vec::new());
        for row in dense.chunks_exact(n) {
            for (c, &v) in row.iter().enumerate().filter(|x| *x.1 > 0) {
                indices.push(c as u32);
                data.push(v);
            }
            indptr.push(indices.len() as u32);
        }
        let names = |p: &str, n: usize| (0..n).map(|i| format!("{p}{i}")).collect();
        let m = CsrMatrix {
            n_rows: GENES,
            n_cols: n,
            indptr,
            indices,
            data,
            barcodes: names("c", n),
            features: names("g", GENES),
        };
        (m, mixed)
    }

    #[test]
    fn doublets_of_different_types_are_found() {
        let (m, mixed) = library(1000, 4, 80);
        let genes: Vec<usize> = (0..m.n_rows).collect();
        let d = detect_doublets(&m, &genes, &DoubletOptions::default()).unwrap();
        let hits = (0..1000).filter(|&i| d.is_doublet[i] && mixed[i]).count();
        let wrong = (0..920).filter(|&i| d.is_doublet[i]).count();
        let real = mixed.iter().filter(|m| **m).count();
        assert!(real > 50 && hits * 10 >= real * 9, "{hits} of {real}");
        assert!(wrong <= 9, "{wrong} single cells called");
        // Three of four random pairs mix two of the four types.
        assert!((d.detectable_fraction - 0.75).abs() < 0.08, "{}", d.detectable_fraction);
        assert!(d.scores.iter().all(|s| (0.0..=1.0).contains(s)));
    }

    #[test]
    fn a_uniform_population_has_few_calls() {
        let (m, _) = library(600, 1, 0);
        let genes: Vec<usize> = (0..m.n_rows).collect();
        let d = detect_doublets(&m, &genes, &DoubletOptions::default()).unwrap();
        let n = d.is_doublet.iter().filter(|x| **x).count();
        assert!(n <= 6, "{n} calls at {:?}", d.threshold);
    }

    #[test]
    fn small_data_sets_are_not_scored() {
        let (m, _) = library(50, 2, 0);
        assert!(detect_doublets(&m, &[0, 1], &DoubletOptions::default()).is_none());
        assert!(detect_doublets(&library(200, 2, 0).0, &[], &DoubletOptions::default()).is_none());
    }

    #[test]
    fn the_threshold_needs_separation() {
        let range = |lo: f64, hi: f64, n: usize| (0..n).map(move |i| lo + (hi - lo) * i as f64 / n as f64);
        let doublets: Vec<f64> = range(0.8, 1.0, 100).collect();
        let cells: Vec<f64> = range(0.1, 0.7, 950).chain(range(0.85, 1.0, 50)).collect();
        assert_eq!(separate(&doublets, &cells, 0.05), Some(0.8));
        assert_eq!(separate(&doublets, &doublets, 0.05), None);
        assert_eq!(separate(&[], &cells, 0.05), None);
    }
}
