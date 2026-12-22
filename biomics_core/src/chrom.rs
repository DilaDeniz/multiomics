//! Chromosome naming shared by every modality.

/// Strip an optional `chr` prefix and unify mitochondrial naming, so that
/// UCSC (`chr1`, `chrM`) and Ensembl (`1`, `MT`) names compare equal.
pub fn normalize_chrom(chrom: &str) -> &str {
    let bare = match chrom.get(..3) {
        Some(p) if p.eq_ignore_ascii_case("chr") && chrom.len() > 3 => &chrom[3..],
        _ => chrom,
    };
    if bare == "M" {
        "MT"
    } else {
        bare
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn chromosome_names_are_unified() {
        assert_eq!(normalize_chrom("chr1"), "1");
        assert_eq!(normalize_chrom("CHRX"), "X");
        assert_eq!(normalize_chrom("chrM"), normalize_chrom("MT"));
        assert_eq!(normalize_chrom("1"), "1");
        assert_eq!(normalize_chrom("chr"), "chr");
    }
}
