//! Parser for Gene Matrix Transposed (.gmt) files and GMT-based pathway enrichment.
//!
//! GMT is a tab-delimited format used by MSigDB and other gene set databases:
//! ```text
//! PATHWAY_NAME\tDESCRIPTION\tGENE1\tGENE2\t...
//! ```
//! Each line is one gene set. Blank lines and comment lines (starting with `#`)
//! are silently skipped. Gene names are stored uppercased for consistent matching.
//!
//! The enrichment method uses Fisher's exact test (one-sided hypergeometric)
//! identical to [`crate::pathway::enrichment_analysis`], enabling direct
//! comparison of results across KEGG built-in pathways and custom GMT files.

use std::io::BufRead;
use std::path::Path;

use anyhow::Context;
use serde::{Deserialize, Serialize};

use crate::pathway::{over_representation, EnrichmentResult};

// ── Public types ──────────────────────────────────────────────────────────────

/// One gene set parsed from a .gmt file.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GmtPathway {
    /// Gene set name (column 1 of the GMT line).
    pub name: String,
    /// Descriptive text or URL (column 2 of the GMT line).
    pub description: String,
    /// Gene identifiers, uppercased for case-insensitive matching.
    pub genes: Vec<String>,
}

// ── Parsing ───────────────────────────────────────────────────────────────────

/// Parse a `.gmt` file into a `Vec<GmtPathway>`.
///
/// # Format
/// ```text
/// PATHWAY_NAME\tDESCRIPTION\tGENE1\tGENE2\t...
/// ```
/// - Column 1: pathway name (must be non-empty).
/// - Column 2: description or URL (may be empty — treated as an empty string).
/// - Columns 3+: gene identifiers (uppercased).
///
/// Lines beginning with `#` and blank lines are skipped.
///
/// # Errors
/// Returns an error if the file cannot be read or contains no gene set. Gzip
/// input is decompressed.
pub fn parse_gmt(path: &Path) -> anyhow::Result<Vec<GmtPathway>> {
    let data = biomics_core::open_input(path)?;
    let sets = parse_gmt_reader(&data[..]).with_context(|| format!("in '{}'", path.display()))?;
    if sets.iter().all(|s| s.genes.is_empty()) {
        anyhow::bail!(
            "'{}' has no gene sets; expected tab-separated NAME, DESCRIPTION, GENE1, GENE2, …",
            path.display()
        );
    }
    Ok(sets)
}

/// Internal parser that works on any `BufRead` (enables in-memory testing).
pub(crate) fn parse_gmt_reader<R: BufRead>(reader: R) -> anyhow::Result<Vec<GmtPathway>> {
    let mut pathways = Vec::new();

    for (line_no, line_result) in reader.lines().enumerate() {
        let line =
            line_result.with_context(|| format!("parse_gmt: I/O error at line {line_no}"))?;

        // Skip blank lines and comment lines
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }

        let mut fields = trimmed.splitn(3, '\t');

        let name = fields
            .next()
            .filter(|s| !s.is_empty())
            .ok_or_else(|| anyhow::anyhow!("parse_gmt: line {line_no} has no name field"))?
            .to_string();

        // Description may be empty (two adjacent tabs or missing)
        let description = fields.next().unwrap_or("").to_string();

        // Remaining genes (column 3 onward) — handle inline tab splitting
        let genes: Vec<String> = match fields.next() {
            None => Vec::new(),
            Some(rest) => rest
                .split('\t')
                .map(|g| g.trim())
                .filter(|g| !g.is_empty())
                .map(|g| g.to_uppercase())
                .collect(),
        };

        pathways.push(GmtPathway {
            name,
            description,
            genes,
        });
    }

    Ok(pathways)
}

// ── Enrichment analysis ───────────────────────────────────────────────────────

/// Over-representation analysis against custom gene sets.
///
/// See [`crate::pathway::over_representation`] for the statistics.
pub fn gmt_enrichment_analysis(
    query_genes: &[String],
    gmt_pathways: &[GmtPathway],
    min_overlap: usize,
    background: Option<&[String]>,
) -> Vec<EnrichmentResult> {
    let sets = gmt_pathways
        .iter()
        .map(|p| (p.name.as_str(), p.name.as_str(), p.genes.iter().map(String::as_str)));
    over_representation(query_genes, sets, min_overlap, background)
}

// ── Tests ─────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Cursor;

    const SAMPLE_GMT: &str = "\
# This is a comment line — should be skipped

HALLMARK_HYPOXIA\thttps://www.gsea-msigdb.org/HALLMARK_HYPOXIA\tVEGFA\tSLC2A1\tPGK1\tENO1\tLDHA\tPKM\tHIF1A
HALLMARK_GLYCOLYSIS\tGlycolysis gene set\tHK2\tPFK1\tALDOA\tGAPDH\tPGK1\tENO1\tPKM\tLDHA\tG6PD
CELL_CYCLE_CORE\t\tCDK1\tCDK2\tCCNA2\tCCNB1\tMCM2\tPCNA
";

    #[test]
    fn test_parse_gmt_in_memory() {
        let cursor = Cursor::new(SAMPLE_GMT);
        let pathways = parse_gmt_reader(cursor).expect("parse should succeed");

        // 3 non-comment, non-blank lines → 3 pathways
        assert_eq!(
            pathways.len(),
            3,
            "expected 3 pathways, got {}",
            pathways.len()
        );

        let hypoxia = &pathways[0];
        assert_eq!(hypoxia.name, "HALLMARK_HYPOXIA");
        assert_eq!(
            hypoxia.genes.len(),
            7,
            "HALLMARK_HYPOXIA should have 7 genes"
        );
        // Genes must be uppercased
        assert!(hypoxia.genes.contains(&"VEGFA".to_string()));
        assert!(hypoxia.genes.contains(&"HIF1A".to_string()));

        let glycolysis = &pathways[1];
        assert_eq!(glycolysis.name, "HALLMARK_GLYCOLYSIS");
        assert_eq!(
            glycolysis.genes.len(),
            9,
            "HALLMARK_GLYCOLYSIS should have 9 genes"
        );

        // Third pathway has an empty description field
        let cc = &pathways[2];
        assert_eq!(cc.name, "CELL_CYCLE_CORE");
        assert_eq!(
            cc.description, "",
            "empty description should parse as empty string"
        );
        assert_eq!(cc.genes.len(), 6);
    }

    #[test]
    fn test_gmt_enrichment_significant() {
        let cursor = Cursor::new(SAMPLE_GMT);
        let pathways = parse_gmt_reader(cursor).unwrap();

        // Query contains all glycolysis genes + a few extra → should strongly enrich HALLMARK_GLYCOLYSIS
        let query = vec![
            "HK2".to_string(),
            "PFK1".to_string(),
            "ALDOA".to_string(),
            "GAPDH".to_string(),
            "PGK1".to_string(),
            "ENO1".to_string(),
            "PKM".to_string(),
            "LDHA".to_string(),
            "G6PD".to_string(),
            "FAKE_GENE_1".to_string(),
            "FAKE_GENE_2".to_string(),
        ];

        let results = gmt_enrichment_analysis(&query, &pathways, 1, None);

        assert!(!results.is_empty(), "should return enrichment results");

        // The top result should be HALLMARK_GLYCOLYSIS with high overlap
        let top = &results[0];
        assert!(
            top.overlap >= 8,
            "expected >= 8 overlapping glycolysis genes, got {}",
            top.overlap
        );
        assert!(
            top.p_value < 0.05,
            "expected significant enrichment for glycolysis, p={}",
            top.p_value
        );

        // padj should be filled and not NaN
        for r in &results {
            assert!(
                !r.padj.is_nan(),
                "padj should not be NaN for {}",
                r.pathway_name
            );
        }
    }

    #[test]
    fn test_gmt_enrichment_min_overlap_filter() {
        let cursor = Cursor::new(SAMPLE_GMT);
        let pathways = parse_gmt_reader(cursor).unwrap();

        // Query overlaps CELL_CYCLE_CORE with only 1 gene
        let query = vec!["CDK1".to_string(), "UNRELATED_GENE".to_string()];

        // With min_overlap=2 the cell cycle pathway should be excluded
        let results = gmt_enrichment_analysis(&query, &pathways, 2, None);
        for r in &results {
            assert!(
                r.overlap >= 2,
                "result {} has overlap {} < min_overlap 2",
                r.pathway_name,
                r.overlap
            );
        }
    }

    #[test]
    fn gzipped_and_windows_files_are_read() {
        use std::io::Write;
        let path = std::env::temp_dir().join(format!("mo_gmt_{}.gmt.gz", std::process::id()));
        let mut e = flate2::write::GzEncoder::new(std::fs::File::create(&path).unwrap(), Default::default());
        e.write_all(b"SET_A\tdesc\tTP53\tkras\r\nSET_B\t\tMYC\r\n").unwrap();
        e.finish().unwrap();
        let p = parse_gmt(&path).unwrap();
        assert_eq!((p.len(), &p[0].genes[..]), (2, &["TP53".to_string(), "KRAS".into()][..]));
        let _ = std::fs::remove_file(path);
    }

    #[test]
    fn a_file_without_gene_sets_is_an_error() {
        let path = std::env::temp_dir().join(format!("mo_gmt_{}.txt", std::process::id()));
        std::fs::write(&path, "gene,value\nTP53,3\n").unwrap();
        assert!(parse_gmt(&path).is_err());
        let _ = std::fs::remove_file(path);
    }
}
