//! Long-read (Nanopore / PacBio) methylation calling via MM/ML BAM auxiliary tags.
//!
//! # MM/ML tag format
//!
//! The SAM/BAM specification (v1.7+) defines two auxiliary tags for base
//! modification information:
//!
//! - **MM** (`MM:Z:…`) — Modified bases descriptor. Each semicolon-separated
//!   clause has the form `<base><strand><type>[?][,<skip>…]`, e.g.
//!   `C+m?,3,1,0;` means 5-methylcytosine (5mC) on the forward strand, with
//!   skip counts 3, 1, 0 between consecutive modified positions. The `?` flag
//!   signals that undetected positions should be treated as having unknown
//!   methylation status rather than being inferred as unmethylated.
//!
//! - **ML** (`ML:B:C,…`) — Probability array. Each `uint8` entry corresponds
//!   to one modification entry in MM, in the same order. A value q stands for
//!   the probability interval \[q/256, (q+1)/256); its midpoint is used.
//!
//! # Scope and limitations
//!
//! This module currently handles **5-methylcytosine (C+m) only**. Other
//! modification codes (e.g. `C+h` for 5-hydroxymethylcytosine, `A+a` for
//! 6-methyladenine) present in the MM tag are silently skipped.
//!
//! CIGAR operations supported for reference-coordinate mapping:
//! `M`, `=`, `X` (consuming both query and reference), `D`/`N` (reference
//! only), `I`/`S` (query only). Hard clips (`H`) and padding (`P`) are
//! handled correctly (neither query nor reference consumed).
//!
//! # Feature flag
//!
//! This module is gated behind the **`longread`** feature to avoid mandatory
//! dependencies on noodles-bam / noodles-sam. Enable with:
//! ```toml
//! epigenomics_core = { path = "…", features = ["longread"] }
//! ```

use anyhow::{Context, Result};
use std::collections::HashMap;
use std::path::Path;

use noodles_bam as bam;
use noodles_sam::alignment::record::cigar::op::Kind as CigarKind;
// The record::Cigar trait must be in scope to call `.iter()` on record_buf::Cigar.
use noodles_sam::alignment::record::Cigar as CigarTrait;
use noodles_sam::alignment::record_buf::data::field::value::Array as BufArray;
use noodles_sam::alignment::record_buf::data::field::Value as BufValue;

use crate::types::MethylationRecord;

// ── Public types ──────────────────────────────────────────────────────────────

/// A single methylation call derived from MM/ML tags in a long-read BAM record.
#[derive(Debug, Clone)]
pub struct LongReadMethCall {
    /// Reference chromosome / contig name.
    pub chrom: String,
    /// 0-based reference position of the modified cytosine.
    pub position: u64,
    /// Methylation probability in \[0.0, 1.0\] decoded from the ML tag
    /// (midpoint of its interval).
    pub methylation_prob: f64,
    /// `true` when `methylation_prob >= min_prob` supplied to
    /// [`parse_longread_methylation`].
    pub is_methylated: bool,
    /// `'+'` for forward-strand reads, `'-'` for reverse-strand reads.
    pub strand: char,
}

// ── Public API ────────────────────────────────────────────────────────────────

/// Parse MM/ML methylation tags from a BAM file.
///
/// Unmapped reads and reads with MAPQ below `min_mapq` are skipped. Positions
/// from the MM tag are located in the read sequence and projected onto the
/// reference through the CIGAR string.
///
/// Records that lack MM or ML tags are silently skipped.
///
/// # Arguments
/// * `path`     – Filesystem path to the BAM file.
/// * `min_mapq` – Minimum mapping quality; reads below this threshold are
///   discarded.
/// * `min_prob` – Probability threshold for calling a site methylated.
///   Typically 0.5.
///
/// # Returns
/// A `Vec<LongReadMethCall>` sorted by `(chrom, position)` ascending.
///
/// # Errors
/// Returns an [`anyhow::Error`] if the BAM file cannot be opened, the header
/// cannot be parsed, or a record is structurally invalid.
pub fn parse_longread_methylation(
    path: &Path,
    min_mapq: u8,
    min_prob: f64,
) -> Result<Vec<LongReadMethCall>> {
    let mut reader = bam::io::reader::Builder
        .build_from_path(path)
        .with_context(|| format!("cannot open BAM file: {}", path.display()))?;

    let header = reader.read_header().context("failed to read BAM header")?;

    let mut calls: Vec<LongReadMethCall> = Vec::new();

    for result in reader.record_bufs(&header) {
        let record = result.context("failed to read BAM record")?;

        // Skip unmapped records (SAM flag 0x4).
        if record.flags().is_unmapped() {
            continue;
        }

        // Apply mapping-quality filter.
        let mapq = record.mapping_quality().map(|m| m.get()).unwrap_or(0);
        if mapq < min_mapq {
            continue;
        }

        // Resolve chromosome name from the reference sequence dictionary.
        let ref_id = match record.reference_sequence_id() {
            Some(id) => id,
            None => continue,
        };
        let chrom = match header.reference_sequences().get_index(ref_id) {
            Some((name, _)) => name.to_string(),
            None => continue,
        };

        // Reference start position — noodles `Position` is 1-based; convert to 0-based u64.
        let ref_start = match record.alignment_start() {
            Some(pos) => usize::from(pos) as u64 - 1,
            None => continue,
        };

        let reverse = record.flags().is_reverse_complemented();
        let data = record.data();
        // `Mm`/`Ml` are the pre-standard spellings still found in older files.
        let tag = |a: &[u8; 2], b: &[u8; 2]| data.get(a).or_else(|| data.get(b));
        let (Some(BufValue::String(mm)), Some(BufValue::Array(BufArray::UInt8(ml)))) =
            (tag(b"MM", b"Mm"), tag(b"ML", b"Ml"))
        else {
            continue; // no base modifications on this record
        };
        let clause = match parse_mm(&String::from_utf8_lossy(mm)) {
            Ok(Some(c)) => c,
            Ok(None) => continue,
            Err(e) => {
                log::warn!("skipping read at {chrom}:{ref_start}: {e:#}");
                continue;
            }
        };

        let q_to_ref = query_to_ref_map(ref_start, record.cigar())?;
        for (i, p) in call_positions(record.sequence().as_ref(), reverse, &clause, ml) {
            // Insertions and soft clips have no reference coordinate.
            if let Some(&position) = q_to_ref.get(&(i as u64)) {
                calls.push(LongReadMethCall {
                    chrom: chrom.clone(),
                    position,
                    methylation_prob: p,
                    is_methylated: p >= min_prob,
                    strand: if reverse { '-' } else { '+' },
                });
            }
        }
    }

    // Sort by (chrom, position) for deterministic, merge-friendly output.
    calls.sort_unstable_by(|a, b| {
        a.chrom
            .cmp(&b.chrom)
            .then_with(|| a.position.cmp(&b.position))
    });

    Ok(calls)
}

/// Aggregate per-read calls into one [`MethylationRecord`] per position: the
/// percentage of reads called methylated. `calls` must be sorted by
/// `(chrom, position)`, as returned by [`parse_longread_methylation`].
pub fn longread_to_methylation_records(calls: &[LongReadMethCall]) -> Vec<MethylationRecord> {
    calls
        .chunk_by(|a, b| a.position == b.position && a.chrom == b.chrom)
        .map(|site| MethylationRecord {
            chrom: site[0].chrom.clone(),
            start: site[0].position,
            end: site[0].position + 1,
            methylation: 100.0 * site.iter().filter(|c| c.is_methylated).count() as f64
                / site.len() as f64,
            gene: None,
        })
        .collect()
}

// ── Private helpers ───────────────────────────────────────────────────────────

/// The 5mC part of an MM tag.
struct CytosineClause {
    skips: Vec<usize>,
    /// Probability of the i-th modification is `ml[ml_offset + i * ml_stride]`.
    ml_offset: usize,
    ml_stride: usize,
    /// Unlisted cytosines are unmodified (`.` or no flag) rather than unknown (`?`).
    unlisted_is_canonical: bool,
}

/// Locate 5mC (`m`, ChEBI 27551) on the sequenced strand in an MM tag.
///
/// Clause grammar (SAM tags §1.7): `[ACGTUN][+-](codes|ChEBI)[.?]?(,skip)*`.
/// In a multi-code clause such as `C+mh` the ML values are interleaved.
fn parse_mm(mm: &str) -> Result<Option<CytosineClause>> {
    let mut ml_offset = 0;
    for clause in mm.split(';').map(str::trim).filter(|c| !c.is_empty()) {
        let (head, list) = clause.split_once(',').unwrap_or((clause, ""));
        let skips = list
            .split(',')
            .filter(|s| !s.is_empty())
            .map(|s| s.trim().parse().with_context(|| format!("invalid skip count in MM tag: {s:?}")))
            .collect::<Result<Vec<usize>>>()?;

        let codes = head.get(2..).unwrap_or("").trim_end_matches(['.', '?']);
        let is_chebi = codes.starts_with(|c: char| c.is_ascii_digit());
        let n_codes = if is_chebi { 1 } else { codes.len().max(1) };
        let index = if is_chebi {
            (codes == "27551").then_some(0)
        } else {
            codes.find('m')
        };
        if let (true, Some(k)) = (head.starts_with("C+"), index) {
            return Ok(Some(CytosineClause {
                skips,
                ml_offset: ml_offset + k,
                ml_stride: n_codes,
                unlisted_is_canonical: !head.ends_with('?'),
            }));
        }
        ml_offset += skips.len() * n_codes;
    }
    Ok(None)
}

/// 5mC probabilities by index into SEQ.
///
/// Skip counts enumerate the cytosines of the read *as sequenced*. SEQ of a
/// reverse-strand alignment is reverse-complemented, so there the cytosines are
/// the Gs of SEQ, counted from its end.
fn call_positions(seq: &[u8], reverse: bool, clause: &CytosineClause, ml: &[u8]) -> Vec<(usize, f64)> {
    let n = seq.len();
    // i-th base of the original read, and its index into SEQ.
    let at = |i: usize| if reverse { n - 1 - i } else { i };
    let (c, g) = if reverse { (b'G', b'C') } else { (b'C', b'G') };
    let is = |i: usize, base: u8| i < n && seq[at(i)].eq_ignore_ascii_case(&base);

    let mut listed = clause.skips.iter().enumerate();
    let mut next = listed.next().map(|(i, &skip)| (i, skip));
    let mut out = Vec::with_capacity(clause.skips.len());
    for i in (0..n).filter(|&i| is(i, c)) {
        match next {
            Some((k, 0)) => {
                if let Some(&p) = ml.get(clause.ml_offset + k * clause.ml_stride) {
                    // A byte q stands for the interval [q/256, (q+1)/256).
                    out.push((at(i), (f64::from(p) + 0.5) / 256.0));
                }
                next = listed.next().map(|(i, &skip)| (i, skip));
                continue;
            }
            Some((k, left)) => next = Some((k, left - 1)),
            None => {}
        }
        // Callers restrict 5mC models to CpG, so only those are informative.
        if clause.unlisted_is_canonical && is(i + 1, g) {
            out.push((at(i), 0.0));
        }
    }
    out
}

/// Build a `HashMap<query_pos, ref_pos>` from a CIGAR string and a reference
/// start position.
///
/// Both positions are 0-based. Only query positions that align to the reference
/// (CIGAR ops `M`, `=`, `X`) are inserted. Insertions and soft-clips advance
/// the query counter without a reference entry. Deletions and skips advance
/// only the reference counter.
fn query_to_ref_map(
    ref_start: u64,
    cigar: &noodles_sam::alignment::record_buf::Cigar,
) -> Result<HashMap<u64, u64>> {
    let mut map = HashMap::new();
    let mut q: u64 = 0;
    let mut r: u64 = ref_start;

    for op_result in cigar.iter() {
        let op = op_result.context("invalid CIGAR operation")?;
        let len = op.len() as u64;
        match op.kind() {
            CigarKind::Match | CigarKind::SequenceMatch | CigarKind::SequenceMismatch => {
                for k in 0..len {
                    map.insert(q + k, r + k);
                }
                q += len;
                r += len;
            }
            CigarKind::Insertion | CigarKind::SoftClip => {
                q += len;
            }
            CigarKind::Deletion | CigarKind::Skip => {
                r += len;
            }
            CigarKind::HardClip | CigarKind::Pad => {
                // Hard clips and padding consume neither query nor reference.
            }
        }
    }

    Ok(map)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn calls(seq: &[u8], reverse: bool, mm: &str, ml: &[u8]) -> Vec<(usize, bool)> {
        let clause = parse_mm(mm).unwrap().expect("5mC clause");
        call_positions(seq, reverse, &clause, ml)
            .into_iter()
            .map(|(i, p)| (i, p >= 0.5))
            .collect()
    }

    #[test]
    fn skips_count_cytosines_not_bases() {
        //          0123456789
        let seq = b"ACATCGTTCG";
        // Skip one C (index 1), modify the C at 4; then modify the next C at 8.
        assert_eq!(calls(seq, false, "C+m?,1,0;", &[255, 10]), [(4, true), (8, false)]);
    }

    #[test]
    fn reverse_reads_count_from_the_end_of_seq() {
        // Original read CGTTCGATGT; SEQ stores its reverse complement.
        let seq = b"ACATCGAACG";
        // First C of the original read pairs with the last G of SEQ (index 9).
        assert_eq!(calls(seq, true, "C+m?,0,0;", &[200, 1]), [(9, true), (5, false)]);
    }

    #[test]
    fn multi_code_and_preceding_clauses_shift_the_ml_index() {
        // Two 6mA values, then interleaved h,m pairs.
        let ml = [1, 2, 10, 250, 240, 5];
        assert_eq!(
            calls(b"CGCGAA", false, "A+a.,0,0;C+hm?,0,0;", &ml),
            [(0, true), (2, false)]
        );
        assert_eq!(calls(b"CG", false, "C+27551?,0;", &[255]), [(0, true)]);
    }

    #[test]
    fn unlisted_cpgs_are_unmethylated_only_without_question_mark() {
        let seq = b"CGCACG";
        assert_eq!(calls(seq, false, "C+m,0;", &[255]), [(0, true), (4, false)]);
        assert_eq!(calls(seq, false, "C+m.,0;", &[255]), [(0, true), (4, false)]);
        assert_eq!(calls(seq, false, "C+m?,0;", &[255]), [(0, true)]);
    }

    #[test]
    fn other_modifications_are_ignored() {
        assert!(parse_mm("A+a,1;C+h?,0;G-m,2;").unwrap().is_none());
        assert!(parse_mm("C+m,x;").is_err());
    }

    #[test]
    fn records_aggregate_reads_per_site() {
        let call = |position, is_methylated| LongReadMethCall {
            chrom: "chr1".into(),
            position,
            methylation_prob: 0.0,
            is_methylated,
            strand: '+',
        };
        let r = longread_to_methylation_records(&[call(5, true), call(5, false), call(9, true)]);
        assert_eq!(r.len(), 2);
        assert_eq!((r[0].start, r[0].methylation), (5, 50.0));
        assert_eq!(r[1].methylation, 100.0);
    }
}
