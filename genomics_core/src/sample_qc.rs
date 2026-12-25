//! Checks on the genotypes of one sample, and whether two samples come from
//! the same person.

use std::collections::HashMap;

use biomics_core::normalize_chrom;
use serde::{Deserialize, Serialize};

use crate::alleles::AlleleChange;
use crate::types::VariantRecord;

/// chrX positions outside both pseudoautosomal regions in GRCh37 and GRCh38.
const NON_PAR_X: std::ops::Range<u64> = 2_781_480..154_931_044;

/// Genotyped chrX sites needed before the sex is inferred.
const MIN_X_SITES: u64 = 50;

/// Shared genotyped sites needed before two samples are compared.
const MIN_SHARED_SITES: u64 = 50;

/// Sex chromosomes suggested by the genotypes.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum SexChromosomes {
    /// Heterozygous sites along chrX: two copies.
    XX,
    /// Hardly any heterozygous site on chrX: one copy.
    XY,
    /// Between the two, as with contamination, mosaicism or a partial loss.
    Unclear,
}

impl SexChromosomes {
    pub fn as_str(&self) -> &'static str {
        match self {
            SexChromosomes::XX => "XX",
            SexChromosomes::XY => "XY",
            SexChromosomes::Unclear => "unclear",
        }
    }
}

/// Genotype statistics of the analysed sample.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct SampleQc {
    pub insertions: u64,
    pub deletions: u64,
    /// Heterozygous and homozygous-alternate SNVs on the autosomes.
    pub het_snvs: u64,
    pub hom_snvs: u64,
    /// About 1.4 to 2 in human genomes, depending on ancestry. A higher ratio
    /// points to contamination, a lower one to related parents.
    pub het_hom_ratio: Option<f64>,
    /// Genotyped SNVs on chrX outside the pseudoautosomal regions.
    pub x_sites: u64,
    pub x_het_fraction: Option<f64>,
    /// Human coordinates only. Absent when chrX has too few genotypes or the
    /// genotypes are those of a somatic caller.
    pub sex_chromosomes: Option<SexChromosomes>,
}

/// Both alleles in ascending order, so that phasing does not matter.
fn diploid(v: &VariantRecord) -> Option<(u8, u8)> {
    match v.gt? {
        [Some(a), Some(b)] => Some((a.min(b), a.max(b))),
        _ => None,
    }
}

/// Somatic callers write `0/1` for every variant, whatever the zygosity. Such
/// genotypes say nothing about sex or identity.
fn is_germline(het: u64, hom: u64) -> bool {
    hom > 0 && het <= 10 * hom
}

fn is_autosome(chrom: &str) -> bool {
    !matches!(normalize_chrom(chrom), "X" | "Y" | "MT" | "x" | "y")
}

/// Summarise the genotypes. `None` when the VCF has no genotyped variant.
pub fn sample_qc(variants: &[VariantRecord]) -> Option<SampleQc> {
    let mut qc = SampleQc::default();
    let (mut any, mut x_het) = (false, 0u64);
    for v in variants {
        let change = v.change();
        match change {
            AlleleChange::Insertion { .. } => qc.insertions += 1,
            AlleleChange::Deletion { .. } => qc.deletions += 1,
            _ => {}
        }
        // One allele alone (`1`) is how haploid callers write a male chrX.
        let het = diploid(v).map(|(a, b)| a != b);
        any |= het.is_some();
        if !matches!(change, AlleleChange::Snv(..)) {
            continue;
        }
        if is_autosome(&v.chrom) {
            qc.het_snvs += u64::from(het == Some(true));
            qc.hom_snvs += u64::from(het == Some(false));
        } else if normalize_chrom(&v.chrom) == "X" && NON_PAR_X.contains(&v.pos) {
            let haploid = matches!(v.gt, Some([Some(_), None]));
            if het.is_some() || haploid {
                qc.x_sites += 1;
                x_het += u64::from(het == Some(true));
            }
        }
    }
    if !any {
        return None;
    }
    qc.het_hom_ratio = (qc.hom_snvs > 0).then(|| qc.het_snvs as f64 / qc.hom_snvs as f64);
    if qc.x_sites > 0 {
        qc.x_het_fraction = Some(x_het as f64 / qc.x_sites as f64);
    }
    let usable = qc.x_sites >= MIN_X_SITES && is_germline(qc.het_snvs, qc.hom_snvs);
    qc.sex_chromosomes = qc.x_het_fraction.filter(|_| usable).map(|f| match f {
        f if f <= 0.15 => SexChromosomes::XY,
        f if f >= 0.35 => SexChromosomes::XX,
        _ => SexChromosomes::Unclear,
    });
    Some(qc)
}

/// What the genotypes say about the origin of two samples.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum DonorMatch {
    Same,
    Different,
    /// Close relatives, contamination or extensive loss of heterozygosity.
    Unclear,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GenotypeConcordance {
    /// Autosomal SNVs with a genotype in both samples.
    pub shared_sites: u64,
    /// Fraction of them with the same genotype.
    pub concordance: f64,
    pub donors: DonorMatch,
}

/// Compare the genotypes at the autosomal SNVs that both samples carry.
///
/// Files that list variants only cannot tell "reference" from "not measured",
/// so sites found in one sample are ignored. At the shared ones, unrelated
/// people agree at about 64 % (allele frequencies distributed as 1/p), samples
/// of one person at nearly all. `None` when there are too few shared sites, or
/// when one of the files holds the genotypes of a somatic caller.
pub fn genotype_concordance(a: &[VariantRecord], b: &[VariantRecord]) -> Option<GenotypeConcordance> {
    type Key<'a> = (&'a str, u64, &'a str, &'a str);
    fn sites(list: &[VariantRecord]) -> impl Iterator<Item = (Key<'_>, (u8, u8))> {
        list.iter()
            .filter(|v| is_autosome(&v.chrom) && matches!(v.change(), AlleleChange::Snv(..)))
            .filter_map(|v| {
                let key = (normalize_chrom(&v.chrom), v.pos, v.ref_allele.as_str(), v.alt_allele.as_str());
                Some((key, diploid(v)?))
            })
    }
    let germline = |list: &[VariantRecord]| {
        let (hom, het): (Vec<_>, Vec<_>) = sites(list).map(|(_, gt)| gt).partition(|(x, y)| x == y);
        is_germline(het.len() as u64, hom.len() as u64)
    };
    if !germline(a) || !germline(b) {
        return None;
    }
    let known: HashMap<Key, (u8, u8)> = sites(a).collect();
    let (mut shared, mut equal) = (0u64, 0u64);
    for (key, gt) in sites(b) {
        if let Some(other) = known.get(&key) {
            shared += 1;
            equal += u64::from(*other == gt);
        }
    }
    if shared < MIN_SHARED_SITES {
        return None;
    }
    let concordance = equal as f64 / shared as f64;
    let donors = match concordance {
        c if c >= 0.9 => DonorMatch::Same,
        c if c <= 0.75 => DonorMatch::Different,
        _ => DonorMatch::Unclear,
    };
    Some(GenotypeConcordance { shared_sites: shared, concordance, donors })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn snv(chrom: &str, pos: u64, gt: [Option<u8>; 2]) -> VariantRecord {
        VariantRecord {
            chrom: chrom.into(),
            pos,
            ref_allele: "A".into(),
            alt_allele: "G".into(),
            gt: Some(gt),
            ..Default::default()
        }
    }
    const HET: [Option<u8>; 2] = [Some(0), Some(1)];
    const HOM: [Option<u8>; 2] = [Some(1), Some(1)];

    /// Autosomal background with a ratio of 2.
    fn background() -> Vec<VariantRecord> {
        (0..300).map(|i| snv("chr1", i, if i % 3 == 0 { HOM } else { HET })).collect()
    }

    fn sex(x: impl Iterator<Item = VariantRecord>) -> Option<SexChromosomes> {
        sample_qc(&background().into_iter().chain(x).collect::<Vec<_>>()).unwrap().sex_chromosomes
    }

    #[test]
    fn sex_follows_heterozygosity_outside_the_pseudoautosomal_regions() {
        let x = |n: u64, every: u64| {
            (0..n).map(move |i| snv("chrX", 5_000_000 + i, if i % every == 0 { HET } else { HOM }))
        };
        assert_eq!(sex(x(100, 2)), Some(SexChromosomes::XX));
        assert_eq!(sex(x(100, 20)), Some(SexChromosomes::XY));
        assert_eq!(sex(x(100, 4)), Some(SexChromosomes::Unclear));
        assert_eq!(sex(x(40, 2)), None, "too few sites");
        // A man is heterozygous in PAR1, and haploid callers write `1`.
        let par = (0..100).map(|i| snv("chrX", 1_000_000 + i, HET));
        let haploid = (0..100).map(|i| snv("X", 5_000_000 + i, [Some(1), None]));
        assert_eq!(sex(par.chain(haploid)), Some(SexChromosomes::XY));
    }

    #[test]
    fn somatic_genotypes_are_not_used() {
        let somatic: Vec<_> =
            (0..500).map(|i| snv(if i < 300 { "1" } else { "X" }, 5_000_000 + i, HET)).collect();
        let qc = sample_qc(&somatic).unwrap();
        assert_eq!((qc.het_snvs, qc.x_sites, qc.sex_chromosomes), (300, 200, None));
        assert!(genotype_concordance(&somatic, &somatic).is_none());
        assert!(sample_qc(&[VariantRecord::default()]).is_none(), "no genotype at all");
    }

    /// Genotypes of unrelated people under Hardy-Weinberg equilibrium.
    fn person(seed: u64) -> Vec<VariantRecord> {
        let mut s = seed;
        let mut rng = move || {
            s = s.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1_442_695_040_888_963_407);
            (s >> 33) as f64 / (1u64 << 31) as f64
        };
        let n = 60_000u64;
        (0..n)
            .filter_map(|i| {
                // Density of the allele frequency proportional to 1/p.
                let p = 0.001f64.powf(1.0 - i as f64 / n as f64);
                let (a, b) = (rng() < p, rng() < p);
                match (a, b) {
                    (true, true) => Some(snv("chr1", i, HOM)),
                    (false, false) => None,
                    (true, false) => Some(snv("chr1", i, [Some(1), Some(0)])),
                    (false, true) => Some(snv("chr1", i, HET)),
                }
            })
            .collect()
    }

    #[test]
    fn donors_are_told_apart() {
        let (a, b) = (person(1), person(2));
        let c = genotype_concordance(&a, &b).unwrap();
        assert_eq!(c.donors, DonorMatch::Different);
        assert!((c.concordance - 0.636).abs() < 0.03, "{}", c.concordance);
        // Same person, `1|0` against `0/1`, other chromosome names, 3 % errors.
        let again: Vec<_> = a
            .iter()
            .enumerate()
            .map(|(i, v)| {
                let gt = if i % 33 == 0 || v.gt == Some(HOM) { HOM } else { HET };
                snv("1", v.pos, gt)
            })
            .collect();
        let c = genotype_concordance(&a, &again).unwrap();
        assert_eq!((c.donors, c.shared_sites), (DonorMatch::Same, a.len() as u64));
        assert!(genotype_concordance(&a[..60], &b).is_none(), "too few shared sites");
    }
}
