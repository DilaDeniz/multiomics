//! Target regions of an exome or a panel, read from a BED file.

use std::collections::HashMap;
use std::path::Path;

use anyhow::{ensure, Context, Result};
use biomics_core::parse::{parse_u64, trim_bytes, ByteLines};
use biomics_core::{normalize_chrom, open_input};

/// Merged genomic intervals; chromosome names match with and without `chr`.
#[derive(Debug, Clone, Default)]
pub struct Regions {
    /// Sorted, non-overlapping, 0-based half-open.
    by_chrom: HashMap<String, Vec<(u64, u64)>>,
}

impl Regions {
    /// Read a BED file (plain or gzip). Overlapping intervals are merged.
    pub fn read(path: &Path) -> Result<Self> {
        let data = open_input(path)?;
        let mut by_chrom: HashMap<String, Vec<(u64, u64)>> = HashMap::new();
        for (i, line) in ByteLines::new(&data).enumerate() {
            let line = trim_bytes(line);
            let skip = [&b"#"[..], b"track", b"browser"].iter().any(|p| line.starts_with(p));
            if line.is_empty() || skip {
                continue;
            }
            let mut cols = line.split(|b| b.is_ascii_whitespace()).filter(|c| !c.is_empty());
            let parsed = (|| {
                let chrom = std::str::from_utf8(cols.next()?).ok()?;
                let (start, end) = (parse_u64(cols.next()?)?, parse_u64(cols.next()?)?);
                (start <= end).then_some((chrom, start, end))
            })();
            // Leaving a target out would silently drop variants.
            let (chrom, start, end) = parsed.with_context(|| {
                format!("'{}' line {}: expected chromosome, start and end", path.display(), i + 1)
            })?;
            if start < end {
                by_chrom.entry(normalize_chrom(chrom).to_string()).or_default().push((start, end));
            }
        }
        ensure!(!by_chrom.is_empty(), "no region in '{}'", path.display());
        for list in by_chrom.values_mut() {
            list.sort_unstable();
            let mut merged: Vec<(u64, u64)> = Vec::with_capacity(list.len());
            for &(start, end) in list.iter() {
                match merged.last_mut() {
                    Some(last) if start <= last.1 => last.1 = last.1.max(end),
                    _ => merged.push((start, end)),
                }
            }
            *list = merged;
        }
        Ok(Self { by_chrom })
    }

    /// Bases covered, counting overlaps once.
    pub fn total_bp(&self) -> u64 {
        self.by_chrom.values().flatten().map(|(s, e)| e - s).sum()
    }

    /// Whether any reference base of a record (1-based `pos`) is covered.
    pub fn overlaps(&self, chrom: &str, pos: u64, ref_len: usize) -> bool {
        let Some(list) = self.by_chrom.get(normalize_chrom(chrom)) else {
            return false;
        };
        let start = pos.saturating_sub(1);
        let end = start + ref_len.max(1) as u64;
        let next = list.partition_point(|r| r.1 <= start);
        list.get(next).is_some_and(|r| r.0 < end)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read(text: &str, tag: &str) -> Result<Regions> {
        let p = std::env::temp_dir().join(format!("mo_regions_{}_{tag}", std::process::id()));
        std::fs::write(&p, text).unwrap();
        let r = Regions::read(&p);
        let _ = std::fs::remove_file(p);
        r
    }

    #[test]
    fn overlaps_are_merged_and_the_ends_are_half_open() {
        let r = read("track x\nchr1\t100\t200\tA\nchr1 150 250\n1\t250\t260\nchrX\t5\t6\n", "merge").unwrap();
        assert_eq!(r.total_bp(), 161);
        // BED 100..260 covers the 1-based positions 101 to 260.
        for (pos, len, hit) in [(100, 1, false), (101, 1, true), (260, 1, true), (261, 1, false), (99, 3, true)] {
            assert_eq!(r.overlaps("1", pos, len), hit, "{pos}+{len}");
        }
        assert!(r.overlaps("X", 6, 1) && !r.overlaps("chr2", 150, 1));
    }

    #[test]
    fn broken_or_empty_files_are_errors() {
        assert!(read("chr1\t100\n", "short").is_err());
        assert!(read("chr1\t200\t100\n", "reversed").is_err());
        assert!(read("# nothing\n", "empty").is_err());
    }
}
