//! Polygenic scores from PGS Catalog scoring files.
//!
//! Weights come from the user (<https://www.pgscatalog.org/>), never from a table
//! built into this program. The result is the plain weighted allele count.
//! Turning it into a risk percentile needs an ancestry-matched reference
//! population, which a single VCF cannot provide, so none is reported.

use std::collections::HashMap;
use std::path::Path;

use anyhow::{bail, Context, Result};
use serde::{Deserialize, Serialize};

use crate::vcf::{parse_gt, select_sample};
use biomics_core::parse::{parse_f64, parse_u64, ByteLines, TabFields};
use biomics_core::{normalize_chrom, open_input};

/// How a genotype turns into a contribution.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Model {
    Additive,
    Dominant,
    Recessive,
}

#[derive(Debug, Clone)]
struct ScoreVariant {
    /// Normalised chromosome and 1-based position, when the file provides them.
    locus: Option<(String, u64)>,
    rsid: Option<String>,
    effect: Vec<u8>,
    other: Option<Vec<u8>>,
    weight: f64,
    model: Model,
}

/// A parsed PGS Catalog scoring file.
#[derive(Debug, Clone)]
pub struct ScoringFile {
    pub pgs_id: String,
    pub trait_reported: String,
    /// Build of the coordinates in use (the harmonised build when present).
    pub genome_build: String,
    variants: Vec<ScoreVariant>,
    /// Entries this program cannot evaluate (haplotypes, interactions).
    n_unsupported: u64,
}

/// One polygenic score evaluated on one sample.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct PrsResult {
    pub pgs_id: String,
    pub trait_reported: String,
    pub genome_build: String,
    /// Σ weight × effect-allele dosage over the genotyped sites.
    pub raw_score: f64,
    pub variants_total: u64,
    pub variants_scored: u64,
    /// variants_scored / variants_total.
    pub coverage: f64,
    /// Sites present in the VCF whose alleles do not fit the scoring file.
    pub allele_mismatches: u64,
    pub note: Option<String>,
}

impl ScoringFile {
    /// Read a scoring file (plain or `.gz`), harmonised or as submitted.
    pub fn read(path: &Path) -> Result<Self> {
        let data = open_input(path)?;
        Self::parse(&data).with_context(|| format!("PGS scoring file '{}'", path.display()))
    }

    fn parse(data: &[u8]) -> Result<Self> {
        let mut meta: HashMap<String, String> = HashMap::new();
        let mut cols: Option<HashMap<String, usize>> = None;
        let mut harmonised = false;
        let mut out = ScoringFile {
            pgs_id: String::new(),
            trait_reported: String::new(),
            genome_build: String::new(),
            variants: Vec::new(),
            n_unsupported: 0,
        };

        for line in ByteLines::new(data) {
            if line.is_empty() {
                continue;
            }
            if let Some(kv) = line.strip_prefix(b"#") {
                if let Some((k, v)) = String::from_utf8_lossy(kv).split_once('=') {
                    meta.insert(k.to_string(), v.trim().to_string());
                }
                continue;
            }
            let fields: Vec<&[u8]> = TabFields::new(line).collect();
            let Some(cols) = &cols else {
                let header: HashMap<String, usize> = fields
                    .iter()
                    .enumerate()
                    .map(|(i, f)| (String::from_utf8_lossy(f).into_owned(), i))
                    .collect();
                for need in ["effect_allele", "effect_weight"] {
                    if !header.contains_key(need) {
                        bail!("column '{need}' is missing (not a supported PGS Catalog scoring file)");
                    }
                }
                harmonised = header.contains_key("hm_pos") && header.contains_key("hm_chr");
                cols = Some(header);
                continue;
            };

            let get = |name: &str| {
                cols.get(name)
                    .and_then(|&i| fields.get(i).copied())
                    .filter(|v| !v.is_empty())
            };
            let flag = |name: &str| get(name).is_some_and(|v| v.eq_ignore_ascii_case(b"true"));
            let (Some(effect), Some(weight)) =
                (get("effect_allele"), get("effect_weight").and_then(parse_f64))
            else {
                out.n_unsupported += 1;
                continue;
            };
            if ["is_haplotype", "is_diplotype", "is_interaction"].iter().any(|c| flag(c)) {
                out.n_unsupported += 1;
                continue;
            }

            let (chr_col, pos_col) = if harmonised {
                ("hm_chr", "hm_pos")
            } else {
                ("chr_name", "chr_position")
            };
            let locus = get(chr_col)
                .and_then(|c| std::str::from_utf8(c).ok())
                .zip(get(pos_col).and_then(parse_u64))
                .map(|(c, p)| (normalize_chrom(c).to_string(), p));
            let rsid = get("hm_rsID")
                .or_else(|| get("rsID"))
                .filter(|r| r.starts_with(b"rs"))
                .map(|r| String::from_utf8_lossy(r).into_owned());

            out.variants.push(ScoreVariant {
                locus,
                rsid,
                effect: effect.to_ascii_uppercase(),
                other: get("other_allele").map(<[u8]>::to_ascii_uppercase),
                weight,
                model: if flag("is_dominant") {
                    Model::Dominant
                } else if flag("is_recessive") {
                    Model::Recessive
                } else {
                    Model::Additive
                },
            });
        }

        if out.variants.is_empty() {
            bail!("no usable variants found");
        }
        let take = |k: &str| meta.get(k).cloned().unwrap_or_default();
        out.pgs_id = take("pgs_id");
        out.trait_reported = take("trait_reported");
        out.genome_build = take(if harmonised { "HmPOS_build" } else { "genome_build" });
        Ok(out)
    }
}

/// Outcome for one scoring-file entry.
#[derive(Clone, Copy, PartialEq)]
enum Site {
    Absent,
    Mismatch,
    Scored(f64),
}

fn evaluate(sv: &ScoreVariant, alleles: &[&[u8]], gt: &[u8]) -> Site {
    let is = |want: &[u8]| alleles.iter().any(|a| a.eq_ignore_ascii_case(want));
    if !is(&sv.effect) || sv.other.as_deref().is_some_and(|o| !is(o)) {
        return Site::Mismatch;
    }
    let dosage = gt
        .iter()
        .filter_map(|&i| alleles.get(usize::from(i)))
        .filter(|a| a.eq_ignore_ascii_case(&sv.effect))
        .count() as f64;
    Site::Scored(match sv.model {
        Model::Additive => sv.weight * dosage,
        Model::Dominant if dosage >= 1.0 => sv.weight,
        Model::Recessive if dosage >= 2.0 => sv.weight,
        _ => 0.0,
    })
}

/// Evaluate scoring files on one sample of a VCF.
///
/// The VCF is read directly rather than through the variant analysis, because
/// homozygous-reference genotypes — not variants — still count towards a score.
pub fn score_vcf(vcf: &Path, sample: Option<&str>, scores: &[ScoringFile]) -> Result<Vec<PrsResult>> {
    let data = open_input(vcf)?;

    let mut by_locus: HashMap<(&str, u64), Vec<(usize, usize)>> = HashMap::new();
    let mut by_rsid: HashMap<&[u8], Vec<(usize, usize)>> = HashMap::new();
    for (s, score) in scores.iter().enumerate() {
        for (i, v) in score.variants.iter().enumerate() {
            if let Some((c, p)) = &v.locus {
                by_locus.entry((c, *p)).or_default().push((s, i));
            } else if let Some(r) = &v.rsid {
                by_rsid.entry(r.as_bytes()).or_default().push((s, i));
            }
        }
    }

    let mut sites: Vec<Vec<Site>> =
        scores.iter().map(|s| vec![Site::Absent; s.variants.len()]).collect();
    let mut tumor_header = None;
    let mut sample_idx = None;

    for line in ByteLines::new(&data) {
        if line.is_empty() {
            continue;
        }
        if line[0] == b'#' {
            if let Some(t) = line.strip_prefix(b"##tumor_sample=") {
                tumor_header = Some(String::from_utf8_lossy(t).trim().to_string());
            } else if line.starts_with(b"#CHROM") {
                let names: Vec<String> = TabFields::new(line)
                    .skip(9)
                    .map(|n| String::from_utf8_lossy(n).into_owned())
                    .collect();
                sample_idx = select_sample(&names, tumor_header.as_deref(), sample)?;
            }
            continue;
        }
        let Some(idx) = sample_idx else {
            bail!("polygenic scoring needs genotypes, but the VCF has no sample column");
        };

        let mut f = TabFields::new(line);
        let (Some(chrom), Some(pos), Some(id)) =
            (f.next().and_then(|c| std::str::from_utf8(c).ok()), f.next().and_then(parse_u64), f.next())
        else {
            continue;
        };
        let hits = by_locus
            .get(&(normalize_chrom(chrom), pos))
            .into_iter()
            .chain(id.split(|&b| b == b';').filter_map(|r| by_rsid.get(r)))
            .flatten();
        let mut hits = hits.peekable();
        if hits.peek().is_none() {
            continue;
        }

        let (Some(r), Some(alt)) = (f.next(), f.next()) else { continue };
        // Skip QUAL, FILTER and INFO; FORMAT follows.
        let (Some(format), Some(call)) = (f.nth(3), f.nth(idx)) else { continue };
        if !format.starts_with(b"GT") {
            continue;
        }
        let Some(gt) = call.split(|&b| b == b':').next().and_then(parse_gt) else { continue };
        if gt[0].is_none() {
            continue; // no-call
        }
        let called: Vec<u8> = gt.iter().flatten().copied().collect();
        let alleles: Vec<&[u8]> = std::iter::once(r).chain(alt.split(|&b| b == b',')).collect();

        for &(s, i) in hits {
            let site = evaluate(&scores[s].variants[i], &alleles, &called);
            // An indel record at the same position must not hide the SNV record.
            if !matches!(sites[s][i], Site::Scored(_)) {
                sites[s][i] = site;
            }
        }
    }

    Ok(scores.iter().zip(sites).map(|(s, st)| summarize(s, &st)).collect())
}

fn summarize(score: &ScoringFile, sites: &[Site]) -> PrsResult {
    let mut raw = 0.0;
    let (mut scored, mut mismatch) = (0u64, 0u64);
    for s in sites {
        match s {
            Site::Scored(x) => {
                raw += x;
                scored += 1;
            }
            Site::Mismatch => mismatch += 1,
            Site::Absent => {}
        }
    }
    let total = sites.len() as u64 + score.n_unsupported;
    let coverage = scored as f64 / total as f64;

    let mut notes = Vec::new();
    if mismatch > scored {
        notes.push(format!(
            "most overlapping sites carry other alleles than the scoring file ({}) — check the genome build",
            score.genome_build
        ));
    }
    if coverage < 0.9 {
        notes.push(format!(
            "only {:.0}% of the score's sites are genotyped; a VCF listing variant sites only omits \
             homozygous-reference genotypes, so this value is not comparable between samples",
            coverage * 100.0
        ));
    }
    if score.n_unsupported > 0 {
        notes.push(format!("{} haplotype/interaction terms ignored", score.n_unsupported));
    }

    PrsResult {
        pgs_id: score.pgs_id.clone(),
        trait_reported: score.trait_reported.clone(),
        genome_build: score.genome_build.clone(),
        raw_score: raw,
        variants_total: total,
        variants_scored: scored,
        coverage,
        allele_mismatches: mismatch,
        note: (!notes.is_empty()).then(|| notes.join("; ")),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const SCORE: &str = "###PGS CATALOG SCORING FILE\n#pgs_id=PGS0TEST\n#trait_reported=Test trait\n\
#genome_build=GRCh37\n#HmPOS_build=GRCh38\n\
rsID\tchr_name\tchr_position\teffect_allele\tother_allele\teffect_weight\thm_rsID\thm_chr\thm_pos\n\
rs1\t1\t5\tG\tA\t0.5\trs1\t1\t100\n\
rs2\t1\t6\tC\tT\t0.25\trs2\t1\t200\n\
rs3\t2\t7\tA\tG\t-1.0\trs3\t\t\n\
rs4\t2\t8\tT\tC\t2.0\trs4\t2\t400\n";

    fn run(score: &str, body: &str, tag: &str) -> PrsResult {
        let p = std::env::temp_dir().join(format!("mo_prs_{}_{tag}.vcf", std::process::id()));
        std::fs::write(
            &p,
            format!("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n{body}"),
        )
        .unwrap();
        let s = ScoringFile::parse(score.as_bytes()).unwrap();
        let r = score_vcf(&p, None, &[s]).unwrap().remove(0);
        let _ = std::fs::remove_file(p);
        r
    }

    #[test]
    fn dosage_uses_harmonised_positions_and_ref_effect_alleles() {
        let r = run(
            SCORE,
            "chr1\t100\t.\tA\tG\t9\tPASS\t.\tGT\t1/1\n\
             chr1\t200\t.\tC\tT\t9\tPASS\t.\tGT:DP\t0/1:9\n\
             chr2\t999\trs3\tG\tA\t9\tPASS\t.\tGT\t0/0\n",
            "dosage",
        );
        // 2×0.5 (hom alt) + 1×0.25 (effect allele is REF) + 0×-1.0 (matched by rsID)
        assert!((r.raw_score - 1.25).abs() < 1e-12, "{}", r.raw_score);
        assert_eq!((r.variants_scored, r.variants_total), (3, 4));
        assert_eq!(r.genome_build, "GRCh38");
        assert!(r.note.unwrap().contains("75%"));
    }

    #[test]
    fn no_overlap_is_reported_as_zero_coverage_not_as_low_risk() {
        let r = run(SCORE, "chr9\t1\t.\tA\tG\t9\tPASS\t.\tGT\t1/1\n", "none");
        assert_eq!(r.variants_scored, 0);
        assert_eq!(r.coverage, 0.0);
        assert!(r.note.is_some());
    }

    #[test]
    fn mismatching_alleles_point_to_the_wrong_build() {
        let r = run(SCORE, "1\t100\t.\tC\tT\t9\tPASS\t.\tGT\t1/1\n", "mismatch");
        assert_eq!((r.variants_scored, r.allele_mismatches), (0, 1));
        assert!(r.note.unwrap().contains("genome build"));
    }

    #[test]
    fn no_calls_are_not_scored() {
        let r = run(SCORE, "1\t100\t.\tA\tG\t9\tPASS\t.\tGT\t./.\n", "nocall");
        assert_eq!(r.variants_scored, 0);
    }

    #[test]
    fn rejects_files_without_weights() {
        assert!(ScoringFile::parse(b"rsID\teffect_allele\nrs1\tA\n").is_err());
    }
}
