//! Horvath multi-tissue epigenetic age clock.
//!
//! Horvath S (2013) "DNA methylation age of human tissues and cell types",
//! Genome Biol 14:R115, doi:10.1186/gb-2013-14-10-r115.
//!
//! The clock was trained on Illumina arrays. Bisulfite or long-read sequencing
//! covers the same CpGs, but low read depth adds noise the model never saw.

use serde::{Deserialize, Serialize};

use crate::horvath_table::{HORVATH_CPGS, INTERCEPT};

/// Below this fraction of clock CpGs no age is reported.
const MIN_COVERAGE: f64 = 0.5;

/// Result of the Horvath epigenetic age clock computation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MethylationAgeResult {
    /// Predicted DNA methylation age in years.
    pub biological_age: f64,
    /// Number of the 353 clock CpGs found in the input.
    pub cpgs_found: usize,
    /// Total clock CpGs (353).
    pub cpgs_total: usize,
    /// Coverage fraction: cpgs_found / cpgs_total. Missing CpGs are imputed
    /// with their median beta value in the training data.
    pub coverage: f64,
    /// "HIGH" (≥ 90 % of CpGs measured), "MODERATE" (≥ 70 %), "LOW" (≥ 50 %).
    pub confidence: String,
    /// Assembly whose coordinates matched the input: "GRCh37" or "GRCh38".
    #[serde(default)]
    pub genome_build: String,
    /// True when biological_age - chronological_age > 5 years (acceleration).
    /// None when no chronological age is provided.
    pub age_accelerated: Option<bool>,
    /// biological_age - chronological_age (positive = older than expected).
    pub age_delta: Option<f64>,
}

/// Inverse of the age transformation in the supplementary R code.
fn anti_trafo(x: f64) -> f64 {
    const ADULT_AGE: f64 = 20.0;
    if x < 0.0 {
        (1.0 + ADULT_AGE) * x.exp() - 1.0
    } else {
        (1.0 + ADULT_AGE) * x + ADULT_AGE
    }
}

/// Estimate DNA methylation age.
///
/// `lookup(chrom, pos)` returns the methylation percentage of the CpG whose C
/// lies at 0-based `pos`; `chrom` has no `chr` prefix. The genome build is the
/// one under which more clock CpGs are found.
///
/// Returns `None` when fewer than half of the clock CpGs are covered.
pub fn compute_methylation_age(
    lookup: impl Fn(&str, u64) -> Option<f64>,
    chronological_age: Option<f64>,
) -> Option<MethylationAgeResult> {
    let measure = |hg38: bool| -> Vec<Option<f64>> {
        HORVATH_CPGS
            .iter()
            .map(|c| lookup(c.chrom, if hg38 { c.hg38 } else { c.hg19 }))
            .collect()
    };
    let count = |v: &[Option<f64>]| v.iter().flatten().count();
    let (b37, b38) = (measure(false), measure(true));
    let (found, genome_build) = if count(&b38) > count(&b37) {
        (b38, "GRCh38")
    } else {
        (b37, "GRCh37")
    };

    let cpgs_found = count(&found);
    let cpgs_total = HORVATH_CPGS.len();
    let coverage = cpgs_found as f64 / cpgs_total as f64;
    if coverage < MIN_COVERAGE {
        return None;
    }

    let predictor = INTERCEPT
        + HORVATH_CPGS
            .iter()
            .zip(&found)
            .map(|(c, m)| c.coef * m.map_or(c.median, |pct| pct / 100.0))
            .sum::<f64>();
    let biological_age = anti_trafo(predictor);
    let age_delta = chronological_age.map(|age| biological_age - age);

    Some(MethylationAgeResult {
        biological_age,
        cpgs_found,
        cpgs_total,
        coverage,
        confidence: match coverage {
            c if c >= 0.9 => "HIGH",
            c if c >= 0.7 => "MODERATE",
            _ => "LOW",
        }
        .to_string(),
        genome_build: genome_build.to_string(),
        age_accelerated: age_delta.map(|d| d > 5.0),
        age_delta,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::HashMap;

    /// Methylation map placing `beta(cpg)` at the coordinates of one build.
    fn sample(
        hg38: bool,
        beta: impl Fn(&crate::horvath_table::ClockCpg) -> f64,
    ) -> HashMap<(String, u64), f64> {
        HORVATH_CPGS
            .iter()
            .map(|c| {
                let pos = if hg38 { c.hg38 } else { c.hg19 };
                ((c.chrom.to_string(), pos), beta(c) * 100.0)
            })
            .collect()
    }

    fn age(m: &HashMap<(String, u64), f64>) -> Option<MethylationAgeResult> {
        compute_methylation_age(|c, p| m.get(&(c.to_string(), p)).copied(), Some(30.0))
    }

    #[test]
    fn table_is_the_published_model() {
        assert_eq!(HORVATH_CPGS.len(), 353);
        let ids: std::collections::HashSet<_> = HORVATH_CPGS.iter().map(|c| c.id).collect();
        assert_eq!(ids.len(), 353, "duplicate probes");
        assert!(HORVATH_CPGS.iter().all(|c| c.coef != 0.0 && (0.0..=1.0).contains(&c.median)));
        let c = HORVATH_CPGS.iter().find(|c| c.id == "cg00075967").unwrap();
        assert_eq!((c.chrom, c.hg19, c.hg38), ("15", 74495353, 74203012));
    }

    #[test]
    fn unmethylated_genome_gives_the_intercept_age() {
        // With all betas 0 the predictor is the intercept: 21 × 0.695507258 + 20.
        let r = age(&sample(false, |_| 0.0)).unwrap();
        assert!((r.biological_age - 34.605_652).abs() < 1e-5, "{}", r.biological_age);
        assert_eq!(r.confidence, "HIGH");
    }

    #[test]
    fn build_is_detected_and_does_not_change_the_age() {
        let a = age(&sample(false, |c| c.median)).unwrap();
        let b = age(&sample(true, |c| c.median)).unwrap();
        assert_eq!((a.genome_build.as_str(), b.genome_build.as_str()), ("GRCh37", "GRCh38"));
        assert!((a.biological_age - b.biological_age).abs() < 1e-9);
        // The median training profile is a middle-aged adult.
        assert!((35.0..45.0).contains(&a.biological_age), "{}", a.biological_age);
        assert_eq!(a.age_accelerated, Some(true));
    }

    #[test]
    fn missing_sites_are_imputed_and_lower_the_confidence() {
        let full = sample(true, |c| c.median);
        let mut m = full.clone();
        for c in HORVATH_CPGS.iter().take(100) {
            m.remove(&(c.chrom.to_string(), c.hg38));
        }
        let r = age(&m).unwrap();
        assert_eq!((r.cpgs_found, r.confidence.as_str()), (253, "MODERATE"));
        assert!((r.biological_age - age(&full).unwrap().biological_age).abs() < 1e-9);

        for c in HORVATH_CPGS.iter().skip(100).take(100) {
            m.remove(&(c.chrom.to_string(), c.hg38));
        }
        assert!(age(&m).is_none(), "too few CpGs must not give an age");
    }
}
