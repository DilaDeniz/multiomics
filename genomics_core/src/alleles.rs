//! Allele classification shared by every biomarker.
//!
//! VCF `ALT` may be multi-allelic (`G,T`), symbolic (`<DEL>`, `<NON_REF>`), a
//! breakend (`G]17:198982]`), a spanning deletion (`*`) or missing (`.`).
//! Comparing raw string lengths misreads all of these as indels, so biomarkers
//! go through [`primary_alt`] and [`classify`] instead.

/// What a REF/ALT pair represents after trimming shared bases.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum AlleleChange<'a> {
    /// Single-nucleotide variant: (ref base, alt base), upper-case.
    Snv(u8, u8),
    /// Multi-nucleotide substitution of equal length.
    Mnv,
    /// Pure insertion of `seq`; `offset` bases of REF precede it.
    Insertion { seq: &'a [u8], offset: usize },
    /// Pure deletion of `seq`; `offset` bases of REF precede it.
    Deletion { seq: &'a [u8], offset: usize },
    /// Net length change combined with a substitution (delins).
    Complex,
    /// Symbolic allele, breakend, `*`, `.` or identical alleles.
    Other,
}

impl AlleleChange<'_> {
    #[inline]
    pub fn is_indel(&self) -> bool {
        matches!(
            self,
            AlleleChange::Insertion { .. } | AlleleChange::Deletion { .. } | AlleleChange::Complex
        )
    }
}

#[inline]
fn is_sequence(allele: &[u8]) -> bool {
    !allele.is_empty() && allele.iter().all(|b| b.is_ascii_alphabetic())
}

/// Index (1-based, as used by the GT field) and bytes of the first ALT allele
/// that is an actual sequence. `None` when the record carries no sequence ALT.
#[inline]
pub fn primary_alt(alt: &[u8]) -> Option<(usize, &[u8])> {
    alt.split(|&b| b == b',')
        .enumerate()
        .find(|(_, a)| is_sequence(a))
        .map(|(i, a)| (i + 1, a))
}

/// Classify a REF / single-ALT pair.
pub fn classify<'a>(reference: &'a [u8], alt: &'a [u8]) -> AlleleChange<'a> {
    if !is_sequence(reference) || !is_sequence(alt) || reference.eq_ignore_ascii_case(alt) {
        return AlleleChange::Other;
    }
    let same = |a: &u8, b: &u8| a.eq_ignore_ascii_case(b);

    // Trim the shared suffix first (keeps indels left-aligned), then the prefix.
    let suffix = reference
        .iter()
        .rev()
        .zip(alt.iter().rev())
        .take(reference.len().min(alt.len()) - 1)
        .take_while(|(a, b)| same(a, b))
        .count();
    let r = &reference[..reference.len() - suffix];
    let a = &alt[..alt.len() - suffix];
    let offset = r.iter().zip(a).take_while(|(x, y)| same(x, y)).count();
    let (r, a) = (&r[offset..], &a[offset..]);

    match (r.len(), a.len()) {
        (0, _) => AlleleChange::Insertion { seq: a, offset },
        (_, 0) => AlleleChange::Deletion { seq: r, offset },
        (1, 1) => AlleleChange::Snv(r[0].to_ascii_uppercase(), a[0].to_ascii_uppercase()),
        (x, y) if x == y => AlleleChange::Mnv,
        _ => AlleleChange::Complex,
    }
}

pub use biomics_core::normalize_chrom;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn multiallelic_snv_is_not_an_indel() {
        let (idx, alt) = primary_alt(b"G,T").unwrap();
        assert_eq!((idx, alt), (1, b"G".as_ref()));
        assert_eq!(classify(b"A", alt), AlleleChange::Snv(b'A', b'G'));
    }

    #[test]
    fn symbolic_and_missing_alleles_are_not_sequences() {
        for alt in [&b"<DEL>"[..], b"<NON_REF>", b"*", b".", b"G]17:198982]", b""] {
            assert_eq!(primary_alt(alt), None, "{}", String::from_utf8_lossy(alt));
        }
        assert_eq!(primary_alt(b"*,T"), Some((2, b"T".as_ref())));
    }

    #[test]
    fn indels_are_trimmed_and_left_aligned() {
        assert_eq!(
            classify(b"CAAA", b"CAA"),
            AlleleChange::Deletion { seq: b"A", offset: 1 }
        );
        assert_eq!(
            classify(b"C", b"CTT"),
            AlleleChange::Insertion { seq: b"TT", offset: 1 }
        );
        // Un-normalised record: the change is one deleted base, not a delins.
        assert_eq!(
            classify(b"GCAT", b"GAT"),
            AlleleChange::Deletion { seq: b"C", offset: 1 }
        );
    }

    #[test]
    fn padded_snv_mnv_and_complex() {
        assert_eq!(classify(b"ACG", b"ATG"), AlleleChange::Snv(b'C', b'T'));
        assert_eq!(classify(b"AC", b"GT"), AlleleChange::Mnv);
        assert_eq!(classify(b"ACG", b"TT"), AlleleChange::Complex);
        assert_eq!(classify(b"a", b"A"), AlleleChange::Other);
    }

    #[test]
    fn non_ascii_alleles_do_not_panic() {
        assert_eq!(classify("Aé".as_bytes(), b"A"), AlleleChange::Other);
    }
}
