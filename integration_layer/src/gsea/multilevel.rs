//! Adaptive multilevel splitting for small GSEA p-values.
//!
//! Plain permutation cannot resolve p-values below 1 / n_perm. The multilevel
//! scheme writes the tail probability as a product of conditional
//! probabilities of about one half: keep the better half of a population of
//! random gene sets, duplicate it, and decorrelate the copies with Metropolis
//! moves that never fall below the current level.
//!
//! Korotkevich G, Sukhov V, Sergushichev A (2021). Fast gene set enrichment
//! analysis. bioRxiv. <https://doi.org/10.1101/060012>

use super::es_walk::positive_score;

/// Gene sets per level; odd, so that the median is one of them.
const POPULATION: usize = 101;

/// p-values are not resolved below this (the default of fgsea before 1.20).
pub const MIN_PVALUE: f64 = 1e-10;

/// SplitMix64: small, seedable and good enough for sampling.
pub(crate) struct Rng(u64);

impl Rng {
    pub(crate) fn new(seed: u64) -> Self {
        Rng(seed)
    }

    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Uniform integer in `0..n`.
    pub(crate) fn below(&mut self, n: usize) -> usize {
        ((self.next() as u128 * n as u128) >> 64) as usize
    }

    /// `k` distinct sorted integers in `0..n` (Floyd's algorithm).
    pub(crate) fn subset(&mut self, n: usize, k: usize) -> Vec<u32> {
        let mut out: Vec<u32> = Vec::with_capacity(k);
        for j in n - k..n {
            let t = self.below(j + 1) as u32;
            match out.binary_search(&t) {
                Ok(_) => out.push(j as u32), // j exceeds every element so far
                Err(i) => out.insert(i, t),
            }
        }
        out
    }
}

/// P(positive deviation ≥ `observed`) for a random set of `k` genes.
pub(crate) fn tail_probability(weights: &[f64], k: usize, observed: f64, rng: &mut Rng) -> f64 {
    let n = weights.len();
    // Guards against rounding when the observed set is itself the optimum.
    let observed = observed - 1e-9;
    let mut population: Vec<(f64, Vec<u32>)> = (0..POPULATION)
        .map(|_| {
            let s = rng.subset(n, k);
            (positive_score(weights, &s), s)
        })
        .collect();
    let mut p = 1.0;

    loop {
        population.sort_by(|a, b| a.0.total_cmp(&b.0));
        let level = population[POPULATION / 2].0;
        let above = population.partition_point(|s| s.0 <= level);
        if level >= observed || above == POPULATION {
            let reached = population.iter().filter(|s| s.0 >= observed).count();
            return (p * reached.max(1) as f64 / POPULATION as f64).max(MIN_PVALUE);
        }
        p *= (POPULATION - above) as f64 / POPULATION as f64;
        if p < MIN_PVALUE {
            return MIN_PVALUE;
        }

        let survivors = POPULATION - above;
        for i in 0..above {
            population[i] = population[above + rng.below(survivors)].clone();
        }
        // Rounds cover the whole population: stopping each set on its own
        // success count would favour sets with many easy neighbours.
        let (mut accepted, mut rounds) = (0, 0);
        while accepted < k * POPULATION && rounds < 10 {
            rounds += 1;
            for (score, set) in &mut population {
                accepted += decorrelate(weights, set, score, level, rng);
            }
        }
    }
}

/// One Metropolis sweep, uniform on `{sets with score > level}`: swap a member
/// for a non-member and undo the swap when the score drops to the level.
/// Returns the number of accepted swaps.
fn decorrelate(
    weights: &[f64],
    set: &mut Vec<u32>,
    score: &mut f64,
    level: f64,
    rng: &mut Rng,
) -> usize {
    let k = set.len();
    let mut accepted = 0;
    for _ in 0..k {
        let out = rng.below(k);
        let new = rng.below(weights.len()) as u32;
        let Err(at) = set.binary_search(&new) else { continue };
        let old = set.remove(out);
        let at = if at > out { at - 1 } else { at };
        set.insert(at, new);
        let s = positive_score(weights, set);
        if s > level {
            *score = s;
            accepted += 1;
        } else {
            set.remove(at);
            set.insert(out, old);
        }
    }
    accepted
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn subsets_are_sorted_distinct_and_uniform() {
        let mut rng = Rng::new(7);
        let mut seen = [0u32; 20];
        for _ in 0..20_000 {
            let s = rng.subset(20, 5);
            assert!(s.windows(2).all(|w| w[0] < w[1]) && s.len() == 5);
            s.iter().for_each(|&i| seen[i as usize] += 1);
        }
        // Expected 5000 each, σ ≈ 61.
        assert!(seen.iter().all(|&c| (4700..5300).contains(&c)), "{seen:?}");
    }

    /// With equal weights only the set of the first k genes scores 1, so the
    /// exact tail probability is 1 / C(n, k).
    #[test]
    fn recovers_exact_small_probabilities() {
        let w = vec![1.0; 50];
        for (k, exact) in [(3, 1.0 / 19_600.0), (5, 1.0 / 2_118_760.0)] {
            let logs: Vec<f64> = (0..20)
                .map(|s| tail_probability(&w, k, 1.0, &mut Rng::new(s)).ln())
                .collect();
            let mean = logs.iter().sum::<f64>() / logs.len() as f64;
            let ratio = (mean - f64::ln(exact)).exp();
            assert!((0.6..1.6).contains(&ratio), "k={k}: ratio {ratio}");
        }
    }
}
