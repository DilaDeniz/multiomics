//! Cancer-specific genomic analyses: tumor purity, kataegis, HRD, LOH, TMB, MSI.

use std::collections::HashMap;

use serde::{Deserialize, Serialize};

use crate::alleles::AlleleChange;
use crate::reference::RefSeqs;
use crate::types::VariantRecord;

// ── Tumor Mutational Burden (TMB) ─────────────────────────────────────────────

/// TMB result: total somatic mutations normalised to megabases of sequenced genome.
///
/// FDA approved pembrolizumab for TMB-H solid tumors (≥10 mut/Mb) in 2020.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TmbResult {
    /// Total variant count used for TMB calculation.
    pub total_variants: u64,
    /// Effective genome size in megabases used for normalization.
    pub genome_mb: f64,
    /// TMB = total_variants / genome_mb.
    pub tmb: f64,
    /// "TMB-H" (≥10), "TMB-L" (1–<10), "TMB-ZERO" (<1), or "INDETERMINATE" when
    /// the burden is only plausible for germline calls.
    pub tmb_class: String,
    /// Source of genome_mb: "WGS (auto)", "WES (auto)", "user-specified".
    pub genome_mb_source: String,
    #[serde(default)]
    pub note: Option<String>,
}

/// Burden above which a call set is taken to contain germline variants.
///
/// A human genome carries 1000–1500 germline variants per Mb, whereas even
/// POLE-mutant ultra-hypermutated tumours rarely exceed a few hundred.
const GERMLINE_LIKE_TMB: f64 = 500.0;

impl TmbResult {
    pub fn is_germline_like(&self) -> bool {
        self.tmb > GERMLINE_LIKE_TMB
    }
}

/// Compute TMB from a variant count and an effective genome size.
///
/// Reference: Chalmers et al. 2017 (Genome Medicine); FDA approval 2020.
pub fn compute_tmb(total_variants: u64, genome_mb: f64, genome_mb_source: &str) -> TmbResult {
    let tmb = if genome_mb > 0.0 {
        total_variants as f64 / genome_mb
    } else {
        0.0
    };
    let germline_like = tmb > GERMLINE_LIKE_TMB;
    let tmb_class = if germline_like {
        "INDETERMINATE".to_string()
    } else if tmb >= 10.0 {
        "TMB-H".to_string()
    } else if tmb >= 1.0 {
        "TMB-L".to_string()
    } else {
        "TMB-ZERO".to_string()
    };
    TmbResult {
        total_variants,
        genome_mb,
        tmb,
        tmb_class,
        genome_mb_source: genome_mb_source.to_string(),
        note: germline_like.then(|| {
            format!(
                "{tmb:.0} variants/Mb is a germline-scale burden. TMB is defined on somatic \
                 mutations — supply a tumour/normal-filtered VCF."
            )
        }),
    }
}

// ── Microsatellite Instability (MSI) ─────────────────────────────────────────

/// MSI assessment from somatic indels.
///
/// With a reference genome this implements the MSIseq decision rule; without
/// one, repeat context is unknown and only a rough heuristic is available.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MsiResult {
    pub total_variants: u64,
    pub total_indels: u64,
    /// Indels whose inserted/deleted sequence is itself a run of ≥3 identical bases.
    pub homopolymer_indels: u64,
    /// Fraction of indels in homopolymer context.
    pub homopolymer_indel_frac: f64,
    /// Fraction of ALL variants that are short (1–4 bp) indels.
    pub short_indel_frac: f64,
    /// Heuristic score: homopolymer_frac × 0.6 + short_indel_frac × 0.4.
    pub msi_score: f64,
    /// With reference: "MSI-H" or "MSS". Without: "MSI-H" (>0.30), "MSI-L"
    /// (0.10–0.30), "MSS". "INDETERMINATE" for germline-scale call sets.
    pub msi_class: String,
    /// Reliability caveat.
    pub note: Option<String>,
    /// Which rule produced `msi_class`.
    #[serde(default)]
    pub method: String,
    /// Indels that change the length of a simple repeat (reference only).
    #[serde(default)]
    pub repeat_indels: Option<u64>,
    /// `repeat_indels` per megabase — "S.ind" in the MSIseq paper.
    #[serde(default)]
    pub repeat_indels_per_mb: Option<f64>,
}

/// MSIseq cut-off on simple-repeat indels per Mb.
///
/// Huang MN et al. (2015) Sci Rep 5:13321, doi:10.1038/srep13321. Trained on
/// 361 TCGA exomes; >98 % concordance with clinical assays on 163 further tumours.
const MSISEQ_S_IND_CUTOFF: f64 = 0.395;

/// Count heuristic indel features that need no reference.
///
/// This is not a validated classifier: prefer [`compute_msi_with_reference`].
pub fn compute_msi(variants: &[VariantRecord]) -> MsiResult {
    let total_variants = variants.len() as u64;
    let mut total_indels: u64 = 0;
    let mut homopolymer_indels: u64 = 0;
    let mut short_indels: u64 = 0; // 1–4 bp indels

    for v in variants {
        match v.change() {
            AlleleChange::Insertion { seq, .. } | AlleleChange::Deletion { seq, .. } => {
                total_indels += 1;
                if seq.len() <= 4 {
                    short_indels += 1;
                }
                if seq.len() >= 3 && seq.iter().all(|b| b.eq_ignore_ascii_case(&seq[0])) {
                    homopolymer_indels += 1;
                }
            }
            AlleleChange::Complex => total_indels += 1,
            _ => {}
        }
    }

    let frac = |n: u64, d: u64| if d == 0 { 0.0 } else { n as f64 / d as f64 };
    let homopolymer_indel_frac = frac(homopolymer_indels, total_indels);
    let short_indel_frac = frac(short_indels, total_variants);
    let msi_score = homopolymer_indel_frac * 0.6 + short_indel_frac * 0.4;

    let msi_class = if msi_score > 0.30 {
        "MSI-H"
    } else if msi_score >= 0.10 {
        "MSI-L"
    } else {
        "MSS"
    };

    let note = if total_indels < 30 {
        "Low indel count — MSI result may be unreliable"
    } else {
        "Heuristic without repeat context — supply --reference for the validated MSIseq rule"
    };

    MsiResult {
        total_variants,
        total_indels,
        homopolymer_indels,
        homopolymer_indel_frac,
        short_indel_frac,
        msi_score,
        msi_class: msi_class.to_string(),
        note: Some(note.to_string()),
        method: "heuristic (no reference)".to_string(),
        repeat_indels: None,
        repeat_indels_per_mb: None,
    }
}

/// Smallest tandem unit of `seq` (`ATAT` → `AT`).
fn repeat_unit(seq: &[u8]) -> &[u8] {
    (1..=seq.len())
        .find(|&u| seq.len().is_multiple_of(u) && seq.chunks(u).all(|c| c.eq_ignore_ascii_case(&seq[..u])))
        .map_or(seq, |u| &seq[..u])
}

/// Does an indel of `seq` at 0-based `pos` change the length of a simple repeat?
///
/// Simple repeats are mononucleotide runs ≥5 bp and di- to tetranucleotide
/// units repeated ≥4 times in the reference.
fn in_simple_repeat(reference: &[u8], pos: usize, seq: &[u8]) -> bool {
    let unit = repeat_unit(seq);
    let u = unit.len();
    if u > 4 || pos > reference.len() {
        return false;
    }
    let is_unit = |c: &&[u8]| c.eq_ignore_ascii_case(unit);
    let right = reference[pos..].chunks_exact(u).take_while(is_unit).count();
    let left = reference[..pos].rchunks_exact(u).take_while(is_unit).count();
    left + right >= if u == 1 { 5 } else { 4 }
}

/// 0-based reference index of the first inserted/deleted base.
fn change_start(v: &VariantRecord, offset: usize) -> Option<usize> {
    usize::try_from(v.pos.checked_sub(1)?).ok()?.checked_add(offset)
}

/// Classify MSI with the MSIseq rule: simple-repeat indels per Mb > 0.395.
///
/// `callable_mb` is the sequenced territory — the same denominator as TMB.
pub fn compute_msi_with_reference(
    variants: &[VariantRecord],
    ref_seqs: &RefSeqs,
    callable_mb: f64,
    germline_like: bool,
) -> MsiResult {
    let mut res = compute_msi(variants);
    let n = variants
        .iter()
        .filter(|v| match v.change() {
            AlleleChange::Insertion { seq, offset } | AlleleChange::Deletion { seq, offset } => {
                match (ref_seqs.get(&v.chrom), change_start(v, offset)) {
                    (Some(r), Some(p)) => in_simple_repeat(r, p, seq),
                    _ => false,
                }
            }
            _ => false,
        })
        .count() as u64;
    let per_mb = if callable_mb > 0.0 { n as f64 / callable_mb } else { 0.0 };

    res.repeat_indels = Some(n);
    res.repeat_indels_per_mb = Some(per_mb);
    res.method = "MSIseq rule (simple-repeat indels/Mb > 0.395)".to_string();
    if germline_like {
        res.msi_class = "INDETERMINATE".to_string();
        res.note = Some("Germline-scale call set — MSI is defined on somatic indels".to_string());
    } else {
        res.msi_class = if per_mb > MSISEQ_S_IND_CUTOFF { "MSI-H" } else { "MSS" }.to_string();
        res.note = Some(
            "Rule trained on exomes; depends on an accurate callable size (--tmb-genome-mb)"
                .to_string(),
        );
    }
    res
}

// ── Tumor Purity ──────────────────────────────────────────────────────────────

/// Tumor purity estimates derived from VAF distribution and methylation data.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TumorPurityResult {
    /// Estimated tumor cell fraction [0.0, 1.0] from VAF distribution.
    /// Formula: purity = 2 × mode_AF for diploid het somatic variants.
    /// None when fewer than 20 heterozygous variants are available.
    pub vaf_purity: Option<f64>,
    /// Estimated tumor fraction from global methylation depletion.
    /// Based on: normal tissue ≈ 70% methylated; tumor shows LINE-1 hypomethylation.
    /// Formula: clamp(1.0 - global_meth_pct / 70.0, 0.0, 1.0).
    /// None when methylation data is absent (global_meth_pct == 0.0).
    pub methylation_purity: Option<f64>,
    /// Consensus estimate: weighted mean (VAF weight=0.7, meth weight=0.3).
    /// None without a VAF-based estimate.
    pub consensus_purity: Option<f64>,
    /// "LOW" (<40%), "MODERATE" (40–70%), "HIGH" (>70%) or "UNKNOWN".
    pub purity_class: String,
    /// Cross-modal discordance flag: true when |vaf_purity - methylation_purity| > 0.25.
    /// Indicates sample heterogeneity or technical artifact.
    pub discordant: bool,
}

/// Estimate tumor purity from allele frequencies and optional methylation data.
///
/// Scientific basis: for diploid heterozygous somatic mutations, the expected VAF
/// is purity/2. The modal VAF peak in a pure tumor sample is therefore ~0.5 for
/// fully clonal variants, and the purity = 2 × mode_AF.
///
/// Reference: Carter et al. 2012 (Nature Biotechnology), ABSOLUTE algorithm.
pub fn estimate_tumor_purity(
    variants: &[VariantRecord],
    global_meth_pct: f64,
) -> TumorPurityResult {
    // Collect AFs in the heterozygous somatic window [0.1, 0.85)
    let afs: Vec<f64> = variants
        .iter()
        .filter_map(|v| v.af.map(|af| af as f64))
        .filter(|&af| af > 0.1 && af < 0.85)
        .collect();

    let vaf_purity = if afs.len() < 20 {
        None
    } else {
        // Bin into 20 bins over [0.1, 0.85)
        const N_BINS: usize = 20;
        const LO: f64 = 0.1;
        const HI: f64 = 0.85;
        const RANGE: f64 = HI - LO;

        let mut bins = [0u64; N_BINS];
        for &af in &afs {
            let bin = ((af - LO) / RANGE * N_BINS as f64) as usize;
            let bin = bin.min(N_BINS - 1);
            bins[bin] += 1;
        }

        // Find the bin with the maximum count
        let (mode_bin, _) = bins
            .iter()
            .enumerate()
            .max_by_key(|(_, &count)| count)
            .unwrap_or((0, &0));

        // Use bin center as mode_af
        let mode_af = LO + (mode_bin as f64 + 0.5) / N_BINS as f64 * RANGE;
        Some((mode_af * 2.0).clamp(0.0, 1.0))
    };

    let methylation_purity = if global_meth_pct > 0.0 {
        Some((1.0 - global_meth_pct / 70.0).clamp(0.0, 1.0))
    } else {
        None
    };

    let consensus_purity = match (vaf_purity, methylation_purity) {
        (Some(v), Some(m)) => Some(v * 0.7 + m * 0.3),
        (Some(v), None) => Some(v),
        // Global hypomethylation varies with tissue and assay; alone it does not
        // determine a purity.
        (None, _) => None,
    };

    let purity_class = match consensus_purity {
        Some(p) if p > 0.7 => "HIGH".to_string(),
        Some(p) if p >= 0.4 => "MODERATE".to_string(),
        Some(_) => "LOW".to_string(),
        None => "UNKNOWN".to_string(),
    };

    let discordant = match (vaf_purity, methylation_purity) {
        (Some(v), Some(m)) => (v - m).abs() > 0.25,
        _ => false,
    };

    TumorPurityResult {
        vaf_purity,
        methylation_purity,
        consensus_purity,
        purity_class,
        discordant,
    }
}

// ── Kataegis ──────────────────────────────────────────────────────────────────

/// A hypermutation focus (kataegis locus) identified by clustered somatic mutations.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct KataegisLocus {
    pub chrom: String,
    pub start: u64,
    pub end: u64,
    pub n_mutations: usize,
    /// Geometric mean inter-mutation distance (bp). Kataegis threshold: < 1000 bp.
    pub geometric_mean_imd: f64,
    /// Most common substitution type in this focus (e.g. "C>T").
    pub dominant_change: String,
}

/// Detect kataegis loci using the Alexandrov et al. 2013 IMD-based algorithm.
///
/// Kataegis is characterised by clusters of mutations with geometric mean
/// inter-mutation distance < 1000 bp. The APOBEC family of cytidine deaminases
/// is the predominant cause, producing characteristic C>T and C>G changes at
/// TpC context (COSMIC SBS2/SBS13).
///
/// Reference: Alexandrov et al. 2013 (Nature), Roberts et al. 2013 (Nature Genetics).
pub fn detect_kataegis(variants: &[VariantRecord]) -> Vec<KataegisLocus> {
    // Group variants by chromosome
    let mut by_chrom: HashMap<&str, Vec<(u64, &VariantRecord)>> = HashMap::new();
    for v in variants {
        // Kataegis is defined on single-base substitutions only.
        if matches!(v.change(), AlleleChange::Snv(..)) {
            by_chrom.entry(&v.chrom).or_default().push((v.pos, v));
        }
    }

    let mut loci: Vec<KataegisLocus> = Vec::new();

    for (chrom, mut positions) in by_chrom {
        if positions.len() < 6 {
            continue;
        }

        // Sort by position
        positions.sort_by_key(|(pos, _)| *pos);

        // Compute IMD array (inter-mutation distances)
        let n = positions.len();
        let imd: Vec<u64> = (0..n - 1)
            .map(|i| positions[i + 1].0.saturating_sub(positions[i].0))
            .collect();

        // Scan for windows of >= 6 consecutive mutations where geometric mean IMD < 1000
        // Use a sliding window approach
        let mut start_idx = 0;
        while start_idx + 5 < n {
            // Window covers variants [start_idx .. start_idx+win_size]
            // with (win_size - 1) IMDs. We need at least 6 mutations => 5 IMDs.
            // Try to extend the window as far as possible while geomean < 1000.

            // Check if a window of exactly 6 starting at start_idx qualifies
            let window_imd: Vec<f64> = (start_idx..start_idx + 5)
                .map(|i| (imd[i] as f64 + 1.0).ln())
                .collect();
            let geomean_6 = (window_imd.iter().sum::<f64>() / window_imd.len() as f64).exp();

            if geomean_6 >= 1000.0 {
                start_idx += 1;
                continue;
            }

            // Extend the window greedily
            let mut end_idx = start_idx + 5; // inclusive: variants[start_idx..=end_idx]
            // imd indices: start_idx .. end_idx (end_idx - start_idx IMDs)
            let mut sum_ln_imd: f64 = (start_idx..end_idx)
                .map(|i| (imd[i] as f64 + 1.0).ln())
                .sum();
            let mut n_imd = (end_idx - start_idx) as f64;

            while end_idx + 1 < n {
                let new_imd_ln = (imd[end_idx] as f64 + 1.0).ln();
                let new_sum = sum_ln_imd + new_imd_ln;
                let new_n = n_imd + 1.0;
                let new_geomean = (new_sum / new_n).exp();
                if new_geomean < 1000.0 {
                    sum_ln_imd = new_sum;
                    n_imd = new_n;
                    end_idx += 1;
                } else {
                    break;
                }
            }

            let n_mutations = end_idx - start_idx + 1;
            let geometric_mean_imd = (sum_ln_imd / n_imd).exp();

            // Compute dominant substitution change among SNPs in this window
            let mut change_counts: HashMap<String, usize> = HashMap::new();
            for (_, v) in positions.iter().take(end_idx + 1).skip(start_idx) {
                if let AlleleChange::Snv(r, a) = v.change() {
                    let key = format!("{}>{}", r as char, a as char);
                    *change_counts.entry(key).or_insert(0) += 1;
                }
            }
            let dominant_change = change_counts
                .into_iter()
                // Tie-break on the label: hash-map order would make reports differ between runs.
                .max_by(|a, b| a.1.cmp(&b.1).then_with(|| b.0.cmp(&a.0)))
                .map(|(k, _)| k)
                .unwrap_or_else(|| "N/A".to_string());

            loci.push(KataegisLocus {
                chrom: chrom.to_string(),
                start: positions[start_idx].0,
                end: positions[end_idx].0,
                n_mutations,
                geometric_mean_imd,
                dominant_change,
            });

            // Advance past this window
            start_idx = end_idx + 1;
        }
    }

    // Sort by chrom then start
    loci.sort_by(|a, b| a.chrom.cmp(&b.chrom).then(a.start.cmp(&b.start)));
    loci
}

// ── HRD Score ─────────────────────────────────────────────────────────────────

/// Homologous recombination deficiency *indicator* derived from indels.
///
/// The composite score is an exploratory heuristic. It is not the genomic-scar
/// HRD score (LOH + TAI + LST) used by clinical assays, which needs allele-
/// specific copy number.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct HrdScore {
    pub total_indels: u64,
    /// Fraction of indels that are 1 bp deletions (often replication slippage).
    pub del_1bp_frac: f64,
    /// Fraction of indels that are 2–5 bp deletions.
    pub del_2_5bp_frac: f64,
    /// Fraction of indels that are 6–50 bp deletions (enriched in HRD tumors).
    pub del_6_50bp_frac: f64,
    /// Fraction of indels that are insertions > 3 bp.
    pub ins_gt3bp_frac: f64,
    /// Fraction of *deletions* with flanking microhomology (COSMIC ID definition:
    /// ≥2 bp deleted, ≥1 bp homology, not a tandem-repeat contraction).
    /// Only populated when a reference FASTA is provided.
    #[serde(default)]
    pub del_with_mh_frac: f64,
    /// Composite HRD-indel score [0.0, 1.0].
    /// Without reference: Score = (del_6_50bp_frac * 0.6 + ins_gt3bp_frac * 0.4).
    /// With reference:    Score = (del_with_mh_frac * 0.7 + del_6_50bp_frac * 0.3).
    pub hrd_indel_score: f64,
    /// "HRD-HIGH" (score > 0.25), "HRD-INTERMEDIATE" (0.1–0.25), "HRD-LOW" (< 0.1).
    pub hrd_class: String,
    /// Note when total_indels < 50: "Low indel count — result may be unreliable".
    pub note: Option<String>,
    /// True when microhomology-based scoring was used (reference FASTA was provided).
    #[serde(default)]
    pub reference_used: bool,
}

/// Compute the HRD-indel score from variant indel size distribution.
///
/// HRD tumors (BRCA1/2 deficient) show an excess of deletions at microhomology
/// (COSMIC ID6 / ID8). Without flanking sequence, deletion LENGTH is the best
/// available proxy.
pub fn compute_hrd_score(variants: &[VariantRecord]) -> HrdScore {
    hrd_score(variants, None)
}

/// HRD-indel score using the reference to detect microhomology at deletions,
/// the feature with the largest weight in HRDetect (Davies et al. 2017, Nat Med).
pub fn compute_hrd_score_with_reference(
    variants: &[VariantRecord],
    ref_seqs: &RefSeqs,
) -> HrdScore {
    hrd_score(variants, Some(ref_seqs))
}

/// Microhomology length at a deletion, following the COSMIC ID-83 definition.
///
/// Re-joining is homology-mediated when the *start* of the deleted sequence
/// matches the bases right of it, or its *end* matches the bases left of it.
/// A full-length match is a tandem-repeat contraction (slippage), not
/// microhomology, and returns 0.
fn microhomology_length(deleted: &[u8], left_flank: &[u8], right_flank: &[u8]) -> usize {
    let eq = |(a, b): &(&u8, &u8)| a.eq_ignore_ascii_case(b);
    let right = deleted.iter().zip(right_flank).take_while(eq).count();
    let left = deleted.iter().rev().zip(left_flank.iter().rev()).take_while(eq).count();
    if right == deleted.len() || left == deleted.len() {
        return 0;
    }
    right.max(left)
}

fn hrd_score(variants: &[VariantRecord], ref_seqs: Option<&RefSeqs>) -> HrdScore {
    let mut del_1bp = 0u64;
    let mut del_2_5bp = 0u64;
    let mut del_6_50bp = 0u64;
    let mut ins_gt3bp = 0u64;
    let mut del_with_mh = 0u64;
    let mut total_dels = 0u64;
    let mut total_indels = 0u64;

    for v in variants {
        match v.change() {
            AlleleChange::Deletion { seq, offset } => {
                total_indels += 1;
                total_dels += 1;
                match seq.len() {
                    1 => del_1bp += 1,
                    2..=5 => del_2_5bp += 1,
                    6..=50 => del_6_50bp += 1,
                    _ => {} // >50 bp deletions not categorized in primary bins
                }
                if seq.len() < 2 {
                    continue;
                }
                let site = ref_seqs
                    .and_then(|r| r.get(&v.chrom))
                    .zip(change_start(v, offset));
                if let Some((r, start)) = site {
                    let end = start.saturating_add(seq.len());
                    if end <= r.len() && microhomology_length(seq, &r[..start], &r[end..]) >= 1 {
                        del_with_mh += 1;
                    }
                }
            }
            AlleleChange::Insertion { seq, .. } => {
                total_indels += 1;
                if seq.len() > 3 {
                    ins_gt3bp += 1;
                }
            }
            AlleleChange::Complex => total_indels += 1,
            _ => {}
        }
    }

    let frac = |n: u64, d: u64| if d == 0 { 0.0 } else { n as f64 / d as f64 };
    let del_6_50bp_frac = frac(del_6_50bp, total_indels);
    let ins_gt3bp_frac = frac(ins_gt3bp, total_indels);
    let del_with_mh_frac = frac(del_with_mh, total_dels);

    let hrd_indel_score = if ref_seqs.is_some() {
        del_with_mh_frac * 0.7 + del_6_50bp_frac * 0.3
    } else {
        del_6_50bp_frac * 0.6 + ins_gt3bp_frac * 0.4
    };

    let hrd_class = if hrd_indel_score > 0.25 {
        "HRD-HIGH"
    } else if hrd_indel_score >= 0.1 {
        "HRD-INTERMEDIATE"
    } else {
        "HRD-LOW"
    };

    HrdScore {
        total_indels,
        del_1bp_frac: frac(del_1bp, total_indels),
        del_2_5bp_frac: frac(del_2_5bp, total_indels),
        del_6_50bp_frac,
        ins_gt3bp_frac,
        del_with_mh_frac,
        hrd_indel_score,
        hrd_class: hrd_class.to_string(),
        note: (total_indels < 50)
            .then(|| "Low indel count — result may be unreliable".to_string()),
        reference_used: ref_seqs.is_some(),
    }
}

// ── LOH ───────────────────────────────────────────────────────────────────────

/// Per-chromosome loss of heterozygosity assessment.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct LohChromosome {
    pub chrom: String,
    /// Number of heterozygous variants used (AF in 0.15–0.85).
    pub n_het_variants: usize,
    /// Median |AF - 0.5| for heterozygous variants on this chromosome.
    /// Expected ~0.05 for balanced diploid; elevated (>0.15) suggests allelic imbalance.
    pub median_af_deviation: f64,
    /// Fraction of het variants with AF < 0.35 or AF > 0.65.
    pub skewed_fraction: f64,
    /// True when median_af_deviation > 0.15 AND n_het_variants >= 10.
    pub loh_flagged: bool,
}

/// Detect loss of heterozygosity per chromosome from allele frequency skewing.
///
/// In normal diploid tissue, heterozygous SNP allele frequencies cluster tightly
/// around 0.5. LOH causes one allele to be lost or amplified, shifting AF toward
/// 0.0 or 1.0. This method uses the median absolute deviation of AF from 0.5 as
/// a chromosome-level LOH indicator.
///
/// Reference: Van Loo et al. 2010 (PNAS), ASCAT algorithm.
pub fn detect_loh(variants: &[VariantRecord]) -> Vec<LohChromosome> {
    // Group variants by chromosome, keep only het variants (AF in [0.15, 0.85])
    let mut by_chrom: HashMap<String, Vec<f64>> = HashMap::new();
    for v in variants {
        if let Some(af) = v.af {
            let af = af as f64;
            if (0.15..=0.85).contains(&af) {
                by_chrom.entry(v.chrom.clone()).or_default().push(af);
            }
        }
    }

    let mut results: Vec<LohChromosome> = by_chrom
        .into_iter()
        .filter(|(_, afs)| afs.len() >= 10)
        .map(|(chrom, afs)| {
            let n = afs.len();

            // Compute |AF - 0.5| deviations
            let mut deviations: Vec<f64> = afs.iter().map(|&af| (af - 0.5).abs()).collect();
            deviations.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));

            // Median of deviations
            let median_af_deviation = if n % 2 == 0 {
                (deviations[n / 2 - 1] + deviations[n / 2]) / 2.0
            } else {
                deviations[n / 2]
            };

            // Fraction of variants with AF < 0.35 or AF > 0.65
            let skewed_count = afs.iter().filter(|&&af| !(0.35..=0.65).contains(&af)).count();
            let skewed_fraction = skewed_count as f64 / n as f64;

            let loh_flagged = median_af_deviation > 0.15;

            LohChromosome {
                chrom,
                n_het_variants: n,
                median_af_deviation,
                skewed_fraction,
                loh_flagged,
            }
        })
        .collect();

    // Sort by skewed_fraction descending (most skewed first)
    results.sort_by(|a, b| {
        b.skewed_fraction
            .partial_cmp(&a.skewed_fraction)
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    results
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::types::TiTvClass;

    fn make_variant(chrom: &str, pos: u64, ref_a: &str, alt_a: &str, af: Option<f32>) -> VariantRecord {
        VariantRecord {
            chrom: chrom.to_string(),
            pos,
            ref_allele: ref_a.to_string(),
            alt_allele: alt_a.to_string(),
            qual: 50.0,
            titv: TiTvClass::Transition,
            af,
            ..Default::default()
        }
    }

    #[test]
    fn test_purity_insufficient_variants() {
        let variants: Vec<VariantRecord> = (0..10)
            .map(|i| make_variant("chr1", i * 1000, "A", "G", Some(0.45)))
            .collect();
        let result = estimate_tumor_purity(&variants, 0.0);
        assert!(result.vaf_purity.is_none());
        assert!(result.methylation_purity.is_none());
    }

    #[test]
    fn test_purity_with_methylation() {
        let result = estimate_tumor_purity(&[], 35.0);
        // meth_purity = clamp(1.0 - 35/70, 0, 1) = 0.5
        assert!((result.methylation_purity.unwrap() - 0.5).abs() < 1e-9);
    }

    #[test]
    fn test_hrd_score_empty() {
        let result = compute_hrd_score(&[]);
        assert_eq!(result.total_indels, 0);
        assert_eq!(result.hrd_class, "HRD-LOW");
    }

    #[test]
    fn test_hrd_score_del_classification() {
        let variants = [
            make_variant("chr1", 100, "AG", "A", None),        // 1 bp deletion
            make_variant("chr1", 200, "ACGT", "A", None),      // 3 bp deletion
            make_variant("chr1", 300, "ACGTACGTA", "A", None), // 8 bp deletion (HRD marker)
        ];
        let result = compute_hrd_score(&variants);
        assert_eq!(result.total_indels, 3);
        assert!((result.del_1bp_frac - 1.0 / 3.0).abs() < 1e-9);
        assert!((result.del_6_50bp_frac - 1.0 / 3.0).abs() < 1e-9);
    }

    fn refs(seq: &str) -> RefSeqs {
        RefSeqs::from([("chr1".to_string(), seq.as_bytes().to_vec())])
    }

    #[test]
    fn microhomology_follows_the_cosmic_definition() {
        // Deleted GTTAC followed by GTCC: 2 bp homology at the right junction.
        assert_eq!(microhomology_length(b"GTTAC", b"AAAA", b"GTCC"), 2);
        // Deleted GTTAC preceded by ..AC: 2 bp homology at the left junction.
        assert_eq!(microhomology_length(b"GTTAC", b"GGAC", b"CCCC"), 2);
        // Tandem repeat contraction is slippage, not microhomology.
        assert_eq!(microhomology_length(b"AT", b"CGAT", b"ATGG"), 0);
        // The former implementation compared the opposite ends and called this 1.
        assert_eq!(microhomology_length(b"GTTAC", b"AAAG", b"TTTT"), 0);
    }

    #[test]
    fn hrd_with_reference_counts_microhomology_deletions() {
        // ref: A GTTAC GTCC...   delete GTTAC (anchor A at pos 1)
        let r = refs("AGTTACGTCCTTTT");
        let v = [make_variant("chr1", 1, "AGTTAC", "A", None)];
        let h = compute_hrd_score_with_reference(&v, &r);
        assert!((h.del_with_mh_frac - 1.0).abs() < 1e-12);
        assert!(h.reference_used);
    }

    #[test]
    fn symbolic_and_multiallelic_alts_do_not_count_as_indels() {
        let v = [
            make_variant("chr1", 1, "A", "G,T", None),
            make_variant("chr1", 2, "A", "<DEL>", None),
            make_variant("chr1", 3, "A", "<INS:ME:ALU>", None),
        ];
        assert_eq!(compute_msi(&v).total_indels, 0);
        assert_eq!(compute_hrd_score(&v).total_indels, 0);
    }

    #[test]
    fn msi_rule_uses_repeat_context_and_rate() {
        //            0123456789
        let r = refs("GCAAAAAAGCTGATATATATCG");
        let in_run = make_variant("chr1", 2, "CA", "C", None); // 6xA run
        let ins_at = make_variant("chr1", 12, "G", "GAT", None); // (AT)4
        let unique = make_variant("chr1", 9, "GC", "G", None);
        let v = [in_run, ins_at, unique];
        let m = compute_msi_with_reference(&v, &r, 5.0, false);
        assert_eq!(m.repeat_indels, Some(2));
        assert_eq!(m.msi_class, "MSI-H"); // 0.4 per Mb
        assert_eq!(compute_msi_with_reference(&v, &r, 6.0, false).msi_class, "MSS");
        assert_eq!(compute_msi_with_reference(&v, &r, 5.0, true).msi_class, "INDETERMINATE");
    }

    #[test]
    fn germline_scale_burden_is_not_called_tmb_high() {
        assert_eq!(compute_tmb(4_000_000, 2800.0, "WGS").tmb_class, "INDETERMINATE");
        assert_eq!(compute_tmb(1_000, 35.0, "WES").tmb_class, "TMB-H");
        assert_eq!(compute_tmb(1_000, 0.0, "bad").tmb, 0.0);
    }

    #[test]
    fn kataegis_ignores_indels() {
        let snvs: Vec<_> = (0..6).map(|i| make_variant("chr1", 100 + i * 50, "C", "T", None)).collect();
        assert_eq!(detect_kataegis(&snvs).len(), 1);
        assert_eq!(detect_kataegis(&snvs)[0].dominant_change, "C>T");
        let indels: Vec<_> = (0..6).map(|i| make_variant("chr1", 100 + i * 50, "CA", "C", None)).collect();
        assert!(detect_kataegis(&indels).is_empty());
    }

    #[test]
    fn test_detect_kataegis_empty() {
        let loci = detect_kataegis(&[]);
        assert!(loci.is_empty());
    }

    #[test]
    fn test_detect_loh_empty() {
        let loci = detect_loh(&[]);
        assert!(loci.is_empty());
    }
}
