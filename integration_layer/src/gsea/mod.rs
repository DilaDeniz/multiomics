//! Pre-ranked gene set enrichment analysis with multilevel p-values.
//!
//! # References
//! * Subramanian A, et al. (2005). Gene set enrichment analysis: A
//!   knowledge-based approach for interpreting genome-wide expression profiles.
//!   PNAS 102(43):15545–15550. <https://doi.org/10.1073/pnas.0506580102>
//! * Korotkevich G, Sukhov V & Sergushichev A (2021). Fast gene set enrichment
//!   analysis. bioRxiv. <https://doi.org/10.1101/060012>

pub mod es_walk;
pub mod multilevel;
pub mod types;

pub use types::GseaResult;

use ahash::{AHashMap, AHashSet};
use biomics_core::statistics::benjamini_hochberg;
use rayon::prelude::*;

use es_walk::{enrichment_score, running_sum};
use multilevel::{tail_probability, Rng};

/// Below this many random sets beyond the observed ES, plain permutation is
/// too coarse and the multilevel sampler takes over.
const MIN_EXCEEDANCES: usize = 10;

const SEED: u64 = 0xBEEF_CAFE_1234_5678;

/// Scores of random gene sets of one size.
struct Null {
    positive: Vec<f64>,
    negative: Vec<f64>,
}

impl Null {
    fn sample(weights: &[f64], k: usize, n_perm: usize) -> Self {
        let mut rng = Rng::new(SEED ^ (k as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15));
        let mut null = Null { positive: Vec::new(), negative: Vec::new() };
        for _ in 0..n_perm {
            let (es, _) = enrichment_score(weights, &rng.subset(weights.len(), k));
            if es >= 0.0 {
                null.positive.push(es);
            } else {
                null.negative.push(-es);
            }
        }
        null
    }
}

/// Run GSEA pre-ranked enrichment analysis.
///
/// # Arguments
/// - `ranked_genes`: genes with their ranking metric (e.g. sign(log2FC) ×
///   −log10(p)), in any order. Names match case-insensitively; repeated genes
///   and non-finite metrics are dropped.
/// - `pathways`: list of `(id, name, genes)` tuples.
/// - `min_size`, `max_size`: bounds on the pathway genes present in the list.
/// - `n_perm`: random sets per distinct pathway size, for the NES and for
///   p-values that plain sampling can resolve.
///
/// # Returns
/// Results sorted by NES descending, with Benjamini-Hochberg correction over
/// all of them.
pub fn gsea_preranked(
    ranked_genes: &[(String, f64)],
    pathways: &[(&str, &str, &[&str])],
    min_size: usize,
    max_size: usize,
    n_perm: usize,
) -> Vec<GseaResult> {
    let mut ranked: Vec<(String, &str, f64)> = ranked_genes
        .iter()
        .filter(|(_, m)| m.is_finite())
        .map(|(g, m)| (g.to_uppercase(), g.as_str(), *m))
        .collect();
    ranked.sort_by(|a, b| b.2.total_cmp(&a.2).then_with(|| a.0.cmp(&b.0)));
    let mut seen = AHashSet::with_capacity(ranked.len());
    ranked.retain(|(g, _, _)| seen.insert(g.clone()));

    let n = ranked.len();
    let rank: AHashMap<&str, u32> =
        ranked.iter().enumerate().map(|(i, (g, _, _))| (g.as_str(), i as u32)).collect();
    let weights: Vec<f64> = ranked.iter().map(|(_, _, m)| m.abs()).collect();
    let reversed: Vec<f64> = weights.iter().rev().copied().collect();

    // A set covering the whole list has no non-members to walk past.
    let max_size = max_size.min(n.saturating_sub(1));
    let eligible: Vec<(usize, Vec<u32>)> = pathways
        .iter()
        .enumerate()
        .filter_map(|(i, (_, _, genes))| {
            let mut hits: Vec<u32> = genes
                .iter()
                .filter_map(|g| {
                    rank.get(*g).or_else(|| rank.get(g.to_uppercase().as_str())).copied()
                })
                .collect();
            hits.sort_unstable();
            hits.dedup();
            (hits.len() >= min_size.max(1) && hits.len() <= max_size).then_some((i, hits))
        })
        .collect();

    // Sets of equal size share their null distribution.
    let mut sizes: Vec<usize> = eligible.iter().map(|(_, h)| h.len()).collect();
    sizes.sort_unstable();
    sizes.dedup();
    let nulls: AHashMap<usize, Null> = sizes
        .into_par_iter()
        .map(|k| (k, Null::sample(&weights, k, n_perm.max(1))))
        .collect::<Vec<_>>()
        .into_iter()
        .collect();

    let mut results: Vec<GseaResult> = eligible
        .into_par_iter()
        .map(|(index, hits)| {
            let (id, name, _) = pathways[index];
            let k = hits.len();
            let (es, peak) = enrichment_score(&weights, &hits);
            let null = &nulls[&k];
            let same_sign = if es >= 0.0 { &null.positive } else { &null.negative };
            let size = es.abs();

            let beyond = same_sign.iter().filter(|&&e| e >= size).count();
            let p_value = if beyond >= MIN_EXCEEDANCES {
                (beyond as f64 + 1.0) / (same_sign.len() as f64 + 1.0)
            } else {
                // A negative score is a positive one on the reversed list.
                let mut rng = Rng::new(SEED.wrapping_add(index as u64).rotate_left(17));
                let w = if es >= 0.0 { &weights } else { &reversed };
                let same_sign_share = (same_sign.len() as f64 + 1.0) / (n_perm.max(1) as f64 + 1.0);
                (tail_probability(w, k, size, &mut rng) / same_sign_share).min(1.0)
            };
            let mean_null = same_sign.iter().sum::<f64>() / same_sign.len() as f64;
            // Without a random set of the same sign there is nothing to scale by.
            let nes = if mean_null > 0.0 { es / mean_null } else { f64::NAN };

            let leading_edge = hits
                .iter()
                .filter(|&&h| if es >= 0.0 { h as usize <= peak } else { h as usize > peak })
                .map(|&h| ranked[h as usize].1.to_string())
                .collect();

            GseaResult {
                pathway_id: id.to_string(),
                pathway_name: name.to_string(),
                es,
                nes,
                p_value,
                padj: f64::NAN,
                n_genes_pathway: k,
                n_genes_ranked: n,
                leading_edge,
                running_sum: running_sum(&weights, &hits),
            }
        })
        .collect();

    let pvals: Vec<f64> = results.iter().map(|r| r.p_value).collect();
    for (r, padj) in results.iter_mut().zip(benjamini_hochberg(&pvals)) {
        r.padj = padj;
    }

    results.sort_by(|a, b| {
        a.nes
            .is_nan()
            .cmp(&b.nes.is_nan())
            .then_with(|| b.nes.total_cmp(&a.nes))
            .then_with(|| a.pathway_id.cmp(&b.pathway_id))
    });
    results
}

#[cfg(test)]
mod tests {
    use super::*;

    fn make_ranked(n: usize) -> Vec<(String, f64)> {
        (0..n)
            .map(|i| (format!("GENE{i:04}"), (n as f64) / 2.0 - (i as f64)))
            .collect()
    }

    fn run(ranked: &[(String, f64)], genes: &[&str], min: usize) -> Vec<GseaResult> {
        gsea_preranked(ranked, &[("PW", "Pathway", genes)], min, 500, 500)
    }

    #[test]
    fn strong_enrichment_gets_a_tiny_p_value() {
        let ranked = make_ranked(200);
        let genes: Vec<&str> = ranked[..20].iter().map(|(g, _)| g.as_str()).collect();
        let r = &run(&ranked, &genes, 5)[0];
        assert!((r.es - 1.0).abs() < 1e-9);
        assert!(r.nes > 1.5, "NES={}", r.nes);
        // Far beyond what 500 permutations resolve.
        assert!(r.p_value < 1e-8, "p={}", r.p_value);
        assert_eq!(r.leading_edge.len(), 20);
        assert_eq!(r.running_sum.len(), 200);
    }

    #[test]
    fn direction_is_symmetric() {
        let ranked = make_ranked(300);
        let up: Vec<&str> = (0..60).step_by(4).map(|i| ranked[i].0.as_str()).collect();
        let down: Vec<&str> = (0..60).step_by(4).map(|i| ranked[299 - i].0.as_str()).collect();
        let (u, d) = (&run(&ranked, &up, 5)[0], &run(&ranked, &down, 5)[0]);
        assert!(u.es > 0.0 && d.es < 0.0 && (u.es + d.es).abs() < 0.02, "{} {}", u.es, d.es);
        assert!((u.p_value.ln() - d.p_value.ln()).abs() < 1.5, "{} {}", u.p_value, d.p_value);
        assert!(d.leading_edge.iter().all(|g| down.contains(&g.as_str())) && !d.leading_edge.is_empty());
    }

    #[test]
    fn p_values_are_uniform_under_the_null() {
        let ranked = make_ranked(500);
        let mut rng = Rng::new(99);
        let sets: Vec<Vec<&str>> = (0..400)
            .map(|_| rng.subset(500, 15).iter().map(|&i| ranked[i as usize].0.as_str()).collect())
            .collect();
        let pathways: Vec<(&str, &str, &[&str])> =
            sets.iter().map(|s| ("PW", "random", s.as_slice())).collect();
        let r = gsea_preranked(&ranked, &pathways, 5, 500, 1000);
        let below = |t: f64| r.iter().filter(|r| r.p_value <= t).count() as f64 / 400.0;
        // Standard errors: 0.011 at 5 %, 0.025 at 50 %.
        assert!((0.015..0.09).contains(&below(0.05)), "{}", below(0.05));
        assert!((0.42..0.58).contains(&below(0.5)), "{}", below(0.5));
    }

    #[test]
    fn input_order_case_and_duplicates_do_not_matter() {
        let ranked = make_ranked(100);
        let mut messy: Vec<(String, f64)> = ranked.iter().rev().cloned().collect();
        messy.push(("gene0000".into(), -500.0 / 11.0));
        messy.push(("NOISE".into(), f64::NAN));
        let (a, b) = (run(&ranked, &["gene0001", "GENE0002", "GENE0002"], 2), run(&messy, &["GENE0001", "GENE0002"], 2));
        assert_eq!((a[0].es, a[0].p_value, a[0].n_genes_pathway), (b[0].es, b[0].p_value, 2));
    }

    #[test]
    fn pathways_outside_the_size_bounds_are_skipped() {
        let ranked = make_ranked(100);
        assert!(run(&ranked, &["GENE0001", "GENE0002"], 5).is_empty());
        assert!(gsea_preranked(&[], &[("P", "P", &["A"])], 1, 10, 10).is_empty());
    }
}
