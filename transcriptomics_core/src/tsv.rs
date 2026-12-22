use std::path::Path;

use anyhow::{bail, Context, Result};

use crate::types::GeneRecord;
use biomics_core::open_input;
use biomics_core::parse::{parse_f64, trim_bytes, ByteLines, TabFields};

/// Parse a genes-by-samples expression matrix (plain or gzip-compressed TSV).
///
/// Expected format:
/// ```text
/// gene_id\tsample1\tsample2\t...
/// GAPDH\t1234.5\t987.6\t...
/// ```
///
/// A header without the leading `gene_id` cell, as written by R's
/// `write.table`, is accepted. Missing or non-numeric cells count as 0.
///
/// Returns both the parsed records and the ordered sample names from the header.
///
/// # Errors
/// Negative values mean the matrix is log- or z-transformed, which none of the
/// downstream statistics can handle.
pub fn parse_tsv(path: &Path) -> Result<(Vec<GeneRecord>, Vec<String>)> {
    let data = open_input(path)?;
    let mut lines = ByteLines::new(&data)
        .map(|l| l.strip_suffix(b"\r").unwrap_or(l))
        .filter(|l| !l.is_empty() && !l.starts_with(b"#"))
        .peekable();

    // ── Header ────────────────────────────────────────────────────────────────
    let header = lines
        .next()
        .with_context(|| format!("Expression matrix TSV '{}' is empty", path.display()))?;
    let mut sample_names: Vec<String> = TabFields::new(header)
        .map(|f| String::from_utf8_lossy(trim_bytes(f)).into_owned())
        .collect();
    let data_width = lines.peek().map_or(0, |l| TabFields::new(l).count());
    if data_width != sample_names.len() + 1 {
        sample_names.remove(0);
    }
    if sample_names.is_empty() {
        bail!(
            "Expression matrix TSV '{}' must have a gene column and at least one sample column, separated by tabs",
            path.display()
        );
    }
    let n_samples = sample_names.len();

    // ── Data rows ─────────────────────────────────────────────────────────────
    // Estimate: ~50 bytes per row average (short gene IDs + float values)
    let mut records = Vec::with_capacity(data.len() / 50);
    let mut n_missing = 0u64;

    for line in lines {
        let mut fields = TabFields::new(line);
        let gene_id = match fields.next().map(trim_bytes) {
            Some(b) if !b.is_empty() => String::from_utf8_lossy(b).into_owned(),
            _ => continue,
        };

        let mut samples = Vec::with_capacity(n_samples);
        for _ in 0..n_samples {
            let val = fields
                .next()
                .and_then(|b| parse_f64(trim_bytes(b)))
                .filter(|v| v.is_finite());
            if val.is_none() {
                n_missing += 1;
            }
            let val = val.unwrap_or(0.0);
            if val < 0.0 {
                bail!(
                    "negative value {val} for gene '{gene_id}' in '{}': the matrix looks log-transformed — supply TPM or raw counts",
                    path.display()
                );
            }
            samples.push(val);
        }
        records.push(GeneRecord { gene_id, samples });
    }

    if n_missing > 0 {
        log::warn!("{n_missing} missing or non-numeric expression values treated as 0");
    }
    log::info!(
        "Parsed {} gene records × {} samples from '{}'",
        records.len(),
        n_samples,
        path.display()
    );

    Ok((records, sample_names))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parse(content: &str, tag: &str) -> Result<(Vec<GeneRecord>, Vec<String>)> {
        let p = std::env::temp_dir().join(format!("mo_tsv_{}_{tag}", std::process::id()));
        std::fs::write(&p, content).unwrap();
        let r = parse_tsv(&p);
        let _ = std::fs::remove_file(p);
        r
    }

    #[test]
    fn standard_and_r_style_headers() {
        let (r, n) = parse("gene\ts1\ts2\r\nA\t1\t2\r\n", "std").unwrap();
        assert_eq!((n.len(), r[0].samples.as_slice()), (2, &[1.0, 2.0][..]));
        let (r, n) = parse("s1\ts2\nA\t1\t2\n", "r").unwrap();
        assert_eq!(n, ["s1", "s2"]);
        assert_eq!(r[0].samples, [1.0, 2.0]);
    }

    #[test]
    fn non_finite_and_missing_cells_become_zero() {
        let (r, _) = parse("gene\ts1\ts2\ts3\nA\tNaN\tinf\tNA\nB\t1\n", "nan").unwrap();
        assert_eq!(r[0].samples, [0.0; 3]);
        assert_eq!(r[1].samples, [1.0, 0.0, 0.0]);
    }

    #[test]
    fn log_transformed_matrix_is_rejected() {
        assert!(parse("gene\ts1\nA\t-1.5\n", "neg").is_err());
        assert!(parse("", "empty").is_err());
        assert!(parse("just_one_column\nA\n", "onecol").is_err());
    }
}
