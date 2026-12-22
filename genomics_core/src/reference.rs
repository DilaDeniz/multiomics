//! Reference genome access for context-dependent biomarkers.

use std::collections::{HashMap, HashSet};
use std::path::Path;

use anyhow::{bail, Result};

use crate::alleles::normalize_chrom;
use crate::types::VariantRecord;
use biomics_core::open_input;

/// Reference sequences keyed by the chromosome names *used in the VCF*.
///
/// `chr1` in the VCF finds `1` in the FASTA and vice versa.
pub type RefSeqs = HashMap<String, Vec<u8>>;

/// How many REF bases were compared with the reference, and how many agreed.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct RefConcordance {
    pub checked: u64,
    pub matched: u64,
}

impl RefConcordance {
    pub fn fraction(&self) -> f64 {
        if self.checked == 0 {
            0.0
        } else {
            self.matched as f64 / self.checked as f64
        }
    }
}

/// Parse FASTA bytes, keeping only the chromosomes named by the variants.
pub fn parse_reference(data: &[u8], variants: &[VariantRecord]) -> RefSeqs {
    parse_chromosomes(data, variants.iter().map(|v| v.chrom.as_str()))
}

/// Parse FASTA bytes, keeping only the named chromosomes.
pub(crate) fn parse_chromosomes<'a>(data: &[u8], names: impl Iterator<Item = &'a str>) -> RefSeqs {
    let names: HashSet<&str> = names.collect();
    let mut wanted: HashMap<&str, Vec<&str>> = HashMap::new();
    for name in names {
        wanted.entry(normalize_chrom(name)).or_default().push(name);
    }

    let mut out = RefSeqs::new();
    let mut current: Option<Vec<&str>> = None;
    let mut seq: Vec<u8> = Vec::new();

    let mut flush = |targets: Option<Vec<&str>>, seq: &mut Vec<u8>| {
        if let Some(names) = targets {
            let s = std::mem::take(seq);
            for n in &names[1..] {
                out.insert(n.to_string(), s.clone());
            }
            out.insert(names[0].to_string(), s);
        }
    };

    for line in biomics_core::parse::ByteLines::new(data) {
        if let Some(header) = line.strip_prefix(b">") {
            flush(current.take(), &mut seq);
            let name = header
                .split(|b| b.is_ascii_whitespace())
                .next()
                .unwrap_or_default();
            // Each reference sequence is used once; alt contigs have distinct names.
            current = std::str::from_utf8(name)
                .ok()
                .and_then(|n| wanted.remove(normalize_chrom(n)));
        } else if current.is_some() {
            seq.extend(line.iter().map(u8::to_ascii_uppercase));
        }
    }
    flush(current.take(), &mut seq);
    out
}

/// Compare every REF allele with the reference sequence.
pub fn ref_concordance(variants: &[VariantRecord], seqs: &RefSeqs) -> RefConcordance {
    let mut c = RefConcordance::default();
    for v in variants {
        let Some(seq) = seqs.get(&v.chrom) else { continue };
        let r = v.ref_allele.as_bytes();
        c.checked += 1;
        let found = v
            .pos
            .checked_sub(1)
            .and_then(|p| usize::try_from(p).ok())
            .and_then(|p| seq.get(p..p.checked_add(r.len())?));
        if found.is_some_and(|s| s.eq_ignore_ascii_case(r)) {
            c.matched += 1;
        }
    }
    c
}

/// Load the reference and verify that it is the assembly the VCF was called on.
///
/// A wrong assembly would silently produce random sequence contexts, so a
/// concordance below 90 % is an error.
pub fn load_reference(path: &Path, variants: &[VariantRecord]) -> Result<RefSeqs> {
    let data = open_input(path)?;
    let seqs = parse_reference(&data, variants);
    if seqs.is_empty() && !variants.is_empty() {
        bail!(
            "reference '{}' contains none of the chromosomes in the VCF",
            path.display()
        );
    }
    let c = ref_concordance(variants, &seqs);
    if c.checked > 0 && c.fraction() < 0.9 {
        bail!(
            "only {:.1}% of REF alleles match reference '{}' — is it the genome build the VCF was called on?",
            c.fraction() * 100.0,
            path.display()
        );
    }
    log::info!(
        "Reference: {} chromosome(s) loaded, {}/{} REF alleles confirmed",
        seqs.len(),
        c.matched,
        c.checked
    );
    Ok(seqs)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn v(chrom: &str, pos: u64, r: &str) -> VariantRecord {
        VariantRecord {
            chrom: chrom.into(),
            pos,
            ref_allele: r.into(),
            alt_allele: "N".into(),
            ..Default::default()
        }
    }

    #[test]
    fn ucsc_and_ensembl_names_are_reconciled() {
        let vars = [v("chr1", 2, "C"), v("X", 1, "T")];
        let seqs = parse_reference(b">1 dna:chromosome\nac\r\ngt\n>2\nAAAA\n>chrX\nTTT\n", &vars);
        assert_eq!(seqs["chr1"], b"ACGT");
        assert_eq!(seqs["X"], b"TTT");
        assert_eq!(seqs.len(), 2);
        assert_eq!(ref_concordance(&vars, &seqs), RefConcordance { checked: 2, matched: 2 });
    }

    #[test]
    fn wrong_build_is_rejected() {
        let p = std::env::temp_dir().join(format!("mo_ref_{}.fa", std::process::id()));
        std::fs::write(&p, ">1\nACGT\n").unwrap();
        assert!(load_reference(&p, &[v("1", 2, "C")]).is_ok());
        let err = load_reference(&p, &[v("1", 2, "G"), v("1", 400, "A")]).unwrap_err();
        assert!(err.to_string().contains("genome build"));
        assert!(load_reference(&p, &[v("7", 2, "G")]).is_err());
        let _ = std::fs::remove_file(p);
    }

    #[test]
    fn positions_beyond_the_contig_do_not_panic() {
        let vars = [v("1", 0, "A"), v("1", u64::MAX, "A")];
        let seqs = parse_reference(b">1\nACGT\n", &vars);
        assert_eq!(ref_concordance(&vars, &seqs).matched, 0);
    }
}
