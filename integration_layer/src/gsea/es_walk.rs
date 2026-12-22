//! Weighted Kolmogorov–Smirnov enrichment score.
//!
//! Subramanian et al. 2005, PNAS 102(43):15545–15550, with exponent p = 1:
//! walking down the ranked list, a gene of the set adds `|metric| / N_R` and any
//! other gene subtracts `1 / (N − N_H)`. The score is the largest deviation from
//! zero and therefore lies in [−1, 1].

/// Enrichment score of a gene set given the sorted positions of its members.
///
/// `weights[i]` is `|metric|` of the gene at rank `i`. Returns the score and the
/// rank at which it is reached. Costs O(set size), not O(ranked list).
pub fn enrichment_score(weights: &[f64], hits: &[u32]) -> (f64, usize) {
    let (top, bottom) = deviations(weights, hits);
    if top.0 >= -bottom.0 {
        top
    } else {
        bottom
    }
}

/// Largest positive deviation only. The multilevel sampler works on this.
pub(crate) fn positive_score(weights: &[f64], hits: &[u32]) -> f64 {
    deviations(weights, hits).0 .0
}

fn deviations(weights: &[f64], hits: &[u32]) -> ((f64, usize), (f64, usize)) {
    let n = weights.len();
    let k = hits.len();
    if k == 0 || k >= n {
        return ((0.0, 0), (0.0, 0));
    }
    let total: f64 = hits.iter().map(|&h| weights[h as usize]).sum();
    let miss = 1.0 / (n - k) as f64;
    let (mut top, mut bottom) = ((0.0f64, 0usize), (0.0f64, 0usize));
    let mut sum = 0.0;
    for (i, &h) in hits.iter().enumerate() {
        let h = h as usize;
        let misses = (h - i) as f64 * miss;
        // The walk is lowest just before a hit and highest right after one.
        let before = sum - misses;
        if before < bottom.0 {
            bottom = (before, h.saturating_sub(1));
        }
        // With all-zero weights every member counts the same.
        sum += if total > 0.0 { weights[h] / total } else { 1.0 / k as f64 };
        let after = sum - misses;
        if after > top.0 {
            top = (after, h);
        }
    }
    (top, bottom)
}

/// Running sum at every rank, for enrichment plots.
pub fn running_sum(weights: &[f64], hits: &[u32]) -> Vec<f64> {
    let (n, k) = (weights.len(), hits.len());
    if k == 0 || k >= n {
        return vec![0.0; n];
    }
    let total: f64 = hits.iter().map(|&h| weights[h as usize]).sum();
    let miss = 1.0 / (n - k) as f64;
    let mut next = hits.iter().peekable();
    let mut sum = 0.0;
    (0..n)
        .map(|i| {
            if next.next_if(|&&h| h as usize == i).is_some() {
                sum += if total > 0.0 { weights[i] / total } else { 1.0 / k as f64 };
            } else {
                sum -= miss;
            }
            sum
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn extreme_sets_reach_plus_and_minus_one() {
        let w: Vec<f64> = (0..100i32).map(|i| f64::from((50 - i).abs())).collect();
        let (es, peak) = enrichment_score(&w, &[0, 1, 2, 3]);
        assert!((es - 1.0).abs() < 1e-12);
        assert_eq!(peak, 3);
        let (es, peak) = enrichment_score(&w, &[96, 97, 98, 99]);
        assert!((es + 1.0).abs() < 1e-12);
        assert_eq!(peak, 95);
    }

    #[test]
    fn matches_a_hand_computed_walk() {
        // Metric 4 3 2 1 0, members at ranks 0 and 3: N_R = 5, miss = 1/3.
        let w = [4.0, 3.0, 2.0, 1.0, 0.0];
        let rs = running_sum(&w, &[0, 3]);
        let want = [0.8, 0.8 - 1.0 / 3.0, 0.8 - 2.0 / 3.0, 1.0 - 2.0 / 3.0, 0.0];
        for (a, b) in rs.iter().zip(want) {
            assert!((a - b).abs() < 1e-12, "{rs:?}");
        }
        assert!((enrichment_score(&w, &[0, 3]).0 - 0.8).abs() < 1e-12);
    }

    #[test]
    fn score_equals_the_extreme_of_the_running_sum() {
        let w: Vec<f64> = (0..200).map(|i| ((i * 37) % 101) as f64 / 10.0).collect();
        for step in 3..40u32 {
            let hits: Vec<u32> = (0..200).filter(|i| (i * i + step) % step < 2).collect();
            let rs = running_sum(&w, &hits);
            let peak = rs.iter().fold(0.0, |a: f64, b| a.max(b.abs()));
            let (es, at) = enrichment_score(&w, &hits);
            assert!((es.abs() - peak).abs() < 1e-9, "step {step}: {es} {peak}");
            assert!((rs[at] - es).abs() < 1e-9);
        }
    }
}
