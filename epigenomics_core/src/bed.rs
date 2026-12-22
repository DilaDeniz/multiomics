use std::path::Path;

use anyhow::{bail, Result};

use crate::types::MethylationRecord;
use biomics_core::open_input;
use biomics_core::parse::{parse_f64, parse_u64, trim_bytes, ByteLines, TabFields};

/// Column layout of a per-cytosine methylation file.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Layout {
    /// `chrom start end value` — percentage, or fraction when `fraction`.
    BedGraph { fraction: bool },
    /// BED5/BED6 with `score` ∈ [0, 1000].
    Score,
    /// Bismark `.cov`: `chrom start end percent n_meth n_unmeth`.
    /// Coordinates are 1-based inclusive (start == end).
    BismarkCov { one_based: bool },
    /// ENCODE bedMethyl and modkit: coverage in column 10, percent in column 11.
    BedMethyl,
}

/// Data lines examined to recognise the layout.
const SNIFF_LINES: usize = 1000;

fn is_header(line: &[u8]) -> bool {
    line.is_empty()
        || line[0] == b'#'
        || line.starts_with(b"track")
        || line.starts_with(b"browser")
}

fn num(field: Option<&&[u8]>) -> Option<f64> {
    field.and_then(|f| parse_f64(trim_bytes(f))).filter(|v| v.is_finite())
}

/// Recognise the layout from the whole set of sampled lines, so that a single
/// ambiguous value (such as `0.5`) cannot change the interpretation of a line.
fn detect_layout(data: &[u8]) -> Option<Layout> {
    let lines = || {
        ByteLines::new(data)
            .filter(|l| !is_header(trim_bytes(l)))
            .map(|l| TabFields::new(l).collect::<Vec<_>>())
            .filter(|c| c.len() >= 4 && parse_u64(c[1]).is_some())
    };
    let sampled: Vec<Vec<&[u8]>> = lines().take(SNIFF_LINES).collect();
    if sampled.is_empty() {
        return None;
    }
    let all = |f: &dyn Fn(&[&[u8]]) -> bool| sampled.iter().all(|c| f(c));

    if all(&|c| c.len() >= 11 && num(c.get(9)).is_some() && num(c.get(10)).is_some()) {
        return Some(Layout::BedMethyl);
    }
    if all(&|c| c.len() == 6 && (3..6).all(|i| num(c.get(i)).is_some())) {
        return Some(Layout::BismarkCov { one_based: all(&|c| c[1] == c[2]) });
    }
    if all(&|c| c.len() >= 5 && num(c.get(4)).is_some()) {
        return Some(Layout::Score);
    }
    if all(&|c| num(c.get(3)).is_some()) {
        // Fractions never exceed 1. Scan the entire file: a hypomethylated
        // stretch at the start of a percentage file also stays below 1.
        let fraction = lines().filter_map(|c| num(c.get(3))).all(|v| v <= 1.0);
        return Some(Layout::BedGraph { fraction });
    }
    None
}

/// Names that describe a cytosine context or modification rather than a gene.
fn gene_name(field: &[u8]) -> Option<String> {
    let s = std::str::from_utf8(trim_bytes(field)).ok()?;
    let is_context = matches!(
        s.to_ascii_uppercase().as_str(),
        "" | "." | "C" | "CG" | "CPG" | "CHG" | "CHH" | "M" | "H" | "5MC" | "5HMC"
    );
    (!is_context && s.parse::<f64>().is_err()).then(|| s.to_string())
}

/// Parse a per-cytosine methylation file, plain or gzip-compressed.
///
/// The layout is detected from the content:
/// - bedGraph (4 columns) with percentages or fractions
/// - BED5/BED6 with a 0–1000 score, optionally a gene in the name column
/// - Bismark coverage (`.bismark.cov`)
/// - ENCODE bedMethyl and `modkit pileup` output (5mC rows)
pub fn parse_bed(path: &Path) -> Result<Vec<MethylationRecord>> {
    let data = open_input(path)?;
    let Some(layout) = detect_layout(&data) else {
        if ByteLines::new(&data).all(|l| is_header(trim_bytes(l))) {
            return Ok(Vec::new());
        }
        bail!(
            "'{}' is not a recognised methylation file (bedGraph, BED6, Bismark .cov or bedMethyl)",
            path.display()
        );
    };
    log::info!("Methylation file layout: {layout:?}");

    // Estimate: a typical 6-col BED line is ~40 bytes
    let mut records = Vec::with_capacity(data.len() / 40);
    let mut n_bad = 0u64;
    for line in ByteLines::new(&data) {
        let line = trim_bytes(line);
        if is_header(line) {
            continue;
        }
        match parse_bed_line(line, layout) {
            Parsed::Record(r) => records.push(r),
            Parsed::Skip => {}
            Parsed::Bad => {
                n_bad += 1;
                if n_bad <= 5 {
                    log::warn!(
                        "Skipping unparseable BED line: {}",
                        String::from_utf8_lossy(&line[..line.len().min(80)])
                    );
                }
            }
        }
    }
    if n_bad > 5 {
        log::warn!("{n_bad} unparseable BED lines skipped in total");
    }

    log::info!(
        "Parsed {} methylation records from '{}'",
        records.len(),
        path.display()
    );
    Ok(records)
}

enum Parsed {
    Record(MethylationRecord),
    /// Valid line without usable 5mC information.
    Skip,
    Bad,
}

/// Parse a single BED data line from a byte slice.
#[inline]
fn parse_bed_line(line: &[u8], layout: Layout) -> Parsed {
    fn read(line: &[u8], layout: Layout) -> Option<Option<MethylationRecord>> {
        let mut cols = TabFields::new(line);
        let chrom = std::str::from_utf8(cols.next()?).ok()?;
        if chrom.is_empty() {
            return None;
        }
        let mut start = parse_u64(cols.next()?)?;
        let end = parse_u64(cols.next()?)?;
        let col4 = cols.next()?;
        let value = |f: &[u8]| parse_f64(trim_bytes(f)).filter(|v| v.is_finite());

        let mut gene = None;
        let methylation = match layout {
            Layout::BedGraph { fraction } => value(col4)? * if fraction { 100.0 } else { 1.0 },
            Layout::BismarkCov { one_based } => {
                if one_based {
                    start = start.checked_sub(1)?;
                }
                value(col4)?
            }
            Layout::Score => {
                gene = gene_name(col4);
                value(cols.next()?)? / 10.0
            }
            Layout::BedMethyl => {
                // modkit writes one row per modification; keep 5mC only.
                let code = col4.split(|&b| b == b',').next()?;
                if matches!(code, b"h" | b"a" | b"21839") {
                    return Some(None);
                }
                let coverage = value(cols.nth(5)?)?;
                if coverage <= 0.0 {
                    return Some(None);
                }
                value(cols.next()?)?
            }
        };

        Some(Some(MethylationRecord {
            chrom: chrom.to_string(),
            start,
            end,
            methylation: methylation.clamp(0.0, 100.0),
            gene,
        }))
    }
    match read(line, layout) {
        Some(Some(r)) => Parsed::Record(r),
        Some(None) => Parsed::Skip,
        None => Parsed::Bad,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parse(content: &str, tag: &str) -> Vec<MethylationRecord> {
        let p = std::env::temp_dir().join(format!("mo_bed_{}_{tag}", std::process::id()));
        std::fs::write(&p, content).unwrap();
        let r = parse_bed(&p).unwrap();
        let _ = std::fs::remove_file(p);
        r
    }

    #[test]
    fn bed6_score_and_gene_names() {
        let r = parse(
            "chr1\t100\t101\tCpG\t850\t+\nchr1\t200\t201\tBRCA1\t750\t+\n",
            "bed6",
        );
        assert!((r[0].methylation - 85.0).abs() < 1e-6);
        assert_eq!(r[0].gene, None, "a cytosine context is not a gene");
        assert_eq!(r[1].gene.as_deref(), Some("BRCA1"));
    }

    #[test]
    fn bedgraph_scale_is_a_property_of_the_file() {
        // 0.5 in a percentage file is half a percent, not 50 %.
        let pct = parse("chr1\t1\t2\t0.5\nchr1\t5\t6\t72.5\n", "pct");
        assert!((pct[0].methylation - 0.5).abs() < 1e-9);
        let frac = parse("chr1\t1\t2\t0.5\nchr1\t5\t6\t1.0\n", "frac");
        assert!((frac[0].methylation - 50.0).abs() < 1e-9);
        assert!((frac[1].methylation - 100.0).abs() < 1e-9);
    }

    #[test]
    fn bismark_coverage() {
        // The count column used to be read as a 0–1000 score.
        let r = parse("chr1\t101\t101\t80\t8\t2\nchr1\t102\t102\t0\t0\t5\n", "cov");
        assert!((r[0].methylation - 80.0).abs() < 1e-9);
        assert_eq!(r[0].start, 100, "Bismark coordinates are 1-based");
        assert_eq!(r[1].methylation, 0.0);
    }

    #[test]
    fn bedmethyl_uses_percent_column_and_drops_other_modifications() {
        let row = |code: &str, cov: u32, pct: f64| {
            format!("chr1\t10\t11\t{code}\t{cov}\t+\t10\t11\t255,0,0\t{cov}\t{pct}\n")
        };
        let r = parse(
            &[row("m", 20, 90.0), row("h", 20, 5.0), row("m", 0, 0.0)].concat(),
            "bedmethyl",
        );
        assert_eq!(r.len(), 1);
        assert!((r[0].methylation - 90.0).abs() < 1e-9);
    }

    #[test]
    fn unrelated_file_is_an_error() {
        let p = std::env::temp_dir().join(format!("mo_bed_{}_bad", std::process::id()));
        std::fs::write(&p, "gene\tTPM\nTP53\t5\n").unwrap();
        assert!(parse_bed(&p).is_err());
        std::fs::write(&p, "").unwrap();
        assert!(parse_bed(&p).unwrap().is_empty());
        let _ = std::fs::remove_file(p);
    }
}
