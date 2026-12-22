use std::path::Path;

use anyhow::{bail, Result};

use crate::alleles::{classify, primary_alt, AlleleChange};
use crate::types::{Impact, TiTvClass, VariantRecord};
use biomics_core::open_input;
use biomics_core::parse::{info_value_bytes, parse_f32, parse_u64, ByteLines, TabFields};

/// Classify a single-nucleotide substitution as transition or transversion.
///
/// Transitions: A↔G (purine-purine) and C↔T (pyrimidine-pyrimidine).
#[inline(always)]
pub fn classify_titv(ref_base: u8, alt_base: u8) -> TiTvClass {
    match (ref_base | 0x20, alt_base | 0x20) {
        // lowercase-normalise then match transition pairs
        (b'a', b'g') | (b'g', b'a') | (b'c', b't') | (b't', b'c') => TiTvClass::Transition,
        (b'a', b'c')
        | (b'a', b't')
        | (b'g', b'c')
        | (b'g', b't')
        | (b'c', b'a')
        | (b'c', b'g')
        | (b't', b'a')
        | (b't', b'g') => TiTvClass::Transversion,
        _ => TiTvClass::Other,
    }
}

/// How a VCF is read.
#[derive(Debug, Clone, Default)]
pub struct VcfOptions {
    /// Sample column to analyse. When unset: the `##tumor_sample=` header
    /// (Mutect2), then a column whose name contains "tumor", then the first.
    pub sample: Option<String>,
    /// Keep records whose FILTER column names a failed filter.
    pub include_filtered: bool,
}

/// Records of one VCF together with what was left out.
#[derive(Debug, Clone, Default)]
pub struct ParsedVcf {
    pub records: Vec<VariantRecord>,
    /// Records dropped because FILTER was neither `PASS` nor `.`.
    pub n_filtered: u64,
    /// Reference blocks (`<NON_REF>`, `.`) and homozygous-reference genotypes.
    pub n_non_variant: u64,
    /// Name of the sample column that supplied genotypes and allele fractions.
    pub sample: Option<String>,
}

/// Positions of the fields we need inside a `|`-separated annotation entry.
#[derive(Debug, Clone, Copy)]
struct AnnLayout {
    impact: usize,
    symbol: usize,
}

/// SnpEff `ANN` and the default VEP `CSQ` both put IMPACT 3rd and SYMBOL 4th.
const DEFAULT_ANN: AnnLayout = AnnLayout { impact: 2, symbol: 3 };

/// Everything learned from the header that is needed to read data lines.
struct LineContext {
    /// 0-based index among the sample columns.
    sample_idx: Option<usize>,
    csq: AnnLayout,
}

/// VEP declares its field order in the header: `... Format: Allele|Consequence|IMPACT|SYMBOL|...">`.
fn parse_csq_layout(header_line: &[u8]) -> Option<AnnLayout> {
    let text = std::str::from_utf8(header_line).ok()?;
    let fmt = text.split("Format:").nth(1)?.trim();
    let fields: Vec<&str> = fmt.trim_end_matches(['"', '>']).split('|').collect();
    let find = |name: &str| fields.iter().position(|f| f.trim() == name);
    Some(AnnLayout {
        impact: find("IMPACT")?,
        symbol: find("SYMBOL")?,
    })
}

/// Most severe impact across all transcripts, and the gene it belongs to.
fn parse_annotation(value: &[u8], layout: AnnLayout) -> (Option<Impact>, Option<String>) {
    let mut best: Option<(Option<Impact>, &[u8])> = None;
    for entry in value.split(|&b| b == b',') {
        let mut impact = None;
        let mut symbol: &[u8] = b"";
        for (i, f) in entry.split(|&b| b == b'|').enumerate() {
            if i == layout.impact {
                impact = Impact::from_bytes(f);
            }
            if i == layout.symbol {
                symbol = f;
            }
        }
        if symbol.is_empty() && impact.is_none() {
            continue;
        }
        if best.is_none_or(|(b, _)| impact > b) {
            best = Some((impact, symbol));
        }
    }
    match best {
        Some((impact, symbol)) => (
            impact,
            std::str::from_utf8(symbol)
                .ok()
                .filter(|s| !s.is_empty())
                .map(str::to_string),
        ),
        None => (None, None),
    }
}

/// Parse a GT value (`0/1`, `1|0`, `./.`, `1`) into up to two allele indices.
pub(crate) fn parse_gt(gt: &[u8]) -> Option<[Option<u8>; 2]> {
    let mut out = [None, None];
    let mut n = 0;
    for part in gt.split(|&b| b == b'/' || b == b'|') {
        if n == 2 {
            break;
        }
        out[n] = parse_u64(part).and_then(|v| u8::try_from(v).ok());
        n += 1;
    }
    (n > 0).then_some(out)
}

/// `n`-th comma-separated number of a FORMAT value.
fn nth_number(value: &[u8], n: usize) -> Option<f32> {
    value.split(|&b| b == b',').nth(n).and_then(parse_f32)
}

/// Variant allele fraction of ALT `alt_idx` (1-based) from the sample column.
fn sample_vaf(format: &[u8], sample: &[u8], alt_idx: usize) -> Option<f32> {
    let get = |key: &[u8]| {
        format
            .split(|&b| b == b':')
            .position(|k| k == key)
            .and_then(|i| sample.split(|&b| b == b':').nth(i))
    };
    // Mutect2 / DeepVariant call it AF or VAF; FA is the legacy MuTect name.
    if let Some(v) = [&b"AF"[..], b"VAF", b"FA"]
        .iter()
        .find_map(|k| get(k).and_then(|v| nth_number(v, alt_idx - 1)))
    {
        return Some(v);
    }
    let ad = get(b"AD")?;
    let depths: Vec<f32> = ad.split(|&b| b == b',').filter_map(parse_f32).collect();
    let total: f32 = depths.iter().sum();
    let alt = *depths.get(alt_idx)?;
    (total > 0.0).then(|| alt / total)
}

enum Line {
    Record(VariantRecord),
    Filtered,
    NonVariant,
}

/// Parse one VCF data line (byte slice, no leading `#`).
#[inline]
fn parse_vcf_line(line: &[u8], ctx: &LineContext, include_filtered: bool) -> Option<Line> {
    let mut fields = TabFields::new(line);

    let chrom_b = fields.next()?;
    let pos = parse_u64(fields.next()?)?;
    let id_b = fields.next()?;
    let ref_b = fields.next()?;
    let alt_b = fields.next()?;
    let qual_b = fields.next()?;
    let filter_b = fields.next()?;
    let info = fields.next().unwrap_or(b".");

    if chrom_b.is_empty() || ref_b.is_empty() || alt_b.is_empty() {
        return None;
    }

    let pass = filter_b == b"PASS";
    if !pass && !include_filtered && !matches!(filter_b, b"." | b"") {
        return Some(Line::Filtered);
    }
    // Reference blocks of a gVCF describe the absence of a variant.
    if matches!(alt_b, b"." | b"<NON_REF>" | b"<*>") {
        return Some(Line::NonVariant);
    }

    let primary = primary_alt(alt_b);

    // ── Sample column ────────────────────────────────────────────────────────
    let format = fields.next();
    let mut gt = None;
    let mut af = None;
    if let (Some(format), Some(idx)) = (format, ctx.sample_idx) {
        if let Some(sample) = fields.nth(idx) {
            if format.starts_with(b"GT") {
                gt = sample.split(|&b| b == b':').next().and_then(parse_gt);
            }
            if let Some((alt_idx, _)) = primary {
                af = sample_vaf(format, sample, alt_idx);
            }
        }
    }
    if let Some(alleles) = gt {
        // Fully called and all-reference: this sample does not carry the variant.
        let called: Vec<u8> = alleles.iter().flatten().copied().collect();
        if !called.is_empty() && called.iter().all(|&a| a == 0) {
            return Some(Line::NonVariant);
        }
    }

    let chrom = std::str::from_utf8(chrom_b).ok()?.to_string();
    let ref_allele = std::str::from_utf8(ref_b).ok()?.to_string();
    let alt_allele = std::str::from_utf8(alt_b).ok()?.to_string();
    let qual = parse_f32(qual_b).filter(|q| q.is_finite()).unwrap_or(0.0);

    let titv = match primary.map(|(_, alt)| classify(ref_b, alt)) {
        Some(AlleleChange::Snv(r, a)) => classify_titv(r, a),
        Some(c) if c.is_indel() => TiTvClass::Indel,
        _ => TiTvClass::Other,
    };

    // INFO/AF is only a fallback: in cohort VCFs it is a population frequency.
    let af = af.or_else(|| {
        let n = primary.map_or(0, |(i, _)| i - 1);
        info_value_bytes(info, b"AF")
            .or_else(|| info_value_bytes(info, b"AF1"))
            .and_then(|v| nth_number(v, n))
    });

    let (impact, ann_gene) = if let Some(v) = info_value_bytes(info, b"ANN") {
        parse_annotation(v, DEFAULT_ANN)
    } else if let Some(v) = info_value_bytes(info, b"CSQ") {
        parse_annotation(v, ctx.csq)
    } else {
        (None, None)
    };
    let gene = info_value_bytes(info, b"GENE")
        .or_else(|| info_value_bytes(info, b"Gene"))
        .and_then(|v| std::str::from_utf8(v).ok())
        .filter(|s| !s.is_empty() && *s != ".")
        .map(str::to_string)
        .or(ann_gene);

    Some(Line::Record(VariantRecord {
        chrom,
        pos,
        rsid: id_b
            .starts_with(b"rs")
            .then(|| String::from_utf8_lossy(id_b).into_owned()),
        ref_allele,
        alt_allele,
        qual,
        pass,
        titv,
        af: af.filter(|v| v.is_finite()),
        gene,
        impact,
        gt,
    }))
}

/// Choose the sample column to analyse.
pub(crate) fn select_sample(
    names: &[String],
    tumor_header: Option<&str>,
    requested: Option<&str>,
) -> Result<Option<usize>> {
    if let Some(want) = requested {
        return match names.iter().position(|n| n == want) {
            Some(i) => Ok(Some(i)),
            None => bail!(
                "Sample '{want}' is not in the VCF (available: {})",
                names.join(", ")
            ),
        };
    }
    if names.is_empty() {
        return Ok(None);
    }
    let by_header = tumor_header.and_then(|t| names.iter().position(|n| n == t));
    let by_name = || names.iter().position(|n| n.to_ascii_lowercase().contains("tumor"));
    Ok(Some(by_header.or_else(by_name).unwrap_or(0)))
}

/// Parse a VCF file (plain or gzip/bgzip) with default options.
pub fn parse_vcf(path: &Path) -> Result<Vec<VariantRecord>> {
    Ok(parse_vcf_with(path, &VcfOptions::default())?.records)
}

/// Parse a VCF file (plain or gzip/bgzip).
///
/// Records with a failing FILTER, gVCF reference blocks and genotypes that are
/// homozygous reference in the analysed sample are counted but not returned.
pub fn parse_vcf_with(path: &Path, opts: &VcfOptions) -> Result<ParsedVcf> {
    let data = open_input(path)?;

    let mut out = ParsedVcf {
        records: Vec::with_capacity(data.len() / 200),
        ..ParsedVcf::default()
    };
    let mut ctx = LineContext {
        sample_idx: None,
        csq: DEFAULT_ANN,
    };
    let mut tumor_header: Option<String> = None;
    let mut saw_columns = false;
    let mut n_bad = 0u64;

    for line in ByteLines::new(&data) {
        if line.is_empty() {
            continue;
        }
        if line[0] == b'#' {
            if let Some(t) = line.strip_prefix(b"##tumor_sample=") {
                tumor_header = Some(String::from_utf8_lossy(t).trim().to_string());
            } else if line.starts_with(b"##INFO=<ID=CSQ") {
                if let Some(layout) = parse_csq_layout(line) {
                    ctx.csq = layout;
                }
            } else if line.starts_with(b"#CHROM") {
                saw_columns = true;
                let names: Vec<String> = TabFields::new(line)
                    .skip(9)
                    .map(|n| String::from_utf8_lossy(n).into_owned())
                    .collect();
                ctx.sample_idx =
                    select_sample(&names, tumor_header.as_deref(), opts.sample.as_deref())?;
                out.sample = ctx.sample_idx.map(|i| names[i].clone());
            }
            continue;
        }
        match parse_vcf_line(line, &ctx, opts.include_filtered) {
            Some(Line::Record(r)) => out.records.push(r),
            Some(Line::Filtered) => out.n_filtered += 1,
            Some(Line::NonVariant) => out.n_non_variant += 1,
            None => {
                n_bad += 1;
                // A wrong file type would otherwise print one warning per line.
                if n_bad <= 5 {
                    log::warn!(
                        "Skipping unparseable VCF line: {}",
                        String::from_utf8_lossy(&line[..line.len().min(80)])
                    );
                }
            }
        }
    }

    if n_bad > 5 {
        log::warn!("{n_bad} unparseable VCF lines skipped in total");
    }
    if n_bad > 0 && !saw_columns && out.records.is_empty() {
        bail!("'{}' does not look like a VCF file", path.display());
    }
    if out.n_filtered > 0 {
        log::info!(
            "{} records with a failing FILTER excluded (use --include-filtered to keep them)",
            out.n_filtered
        );
    }
    log::info!(
        "Parsed {} variant records from '{}'",
        out.records.len(),
        path.display()
    );
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn ctx(sample_idx: Option<usize>) -> LineContext {
        LineContext { sample_idx, csq: DEFAULT_ANN }
    }

    fn record(line: &[u8]) -> VariantRecord {
        match parse_vcf_line(line, &ctx(Some(0)), false) {
            Some(Line::Record(r)) => r,
            _ => panic!("expected a record"),
        }
    }

    #[test]
    fn test_classify_titv() {
        assert_eq!(classify_titv(b'A', b'G'), TiTvClass::Transition);
        assert_eq!(classify_titv(b'C', b'T'), TiTvClass::Transition);
        assert_eq!(classify_titv(b'A', b'C'), TiTvClass::Transversion);
        assert_eq!(classify_titv(b'G', b'T'), TiTvClass::Transversion);
    }

    #[test]
    fn test_parse_vcf_line() {
        let rec = record(b"chr1\t100\trs1\tA\tG\t50.0\tPASS\tAF=0.35;GENE=BRCA1");
        assert_eq!(rec.chrom, "chr1");
        assert_eq!(rec.pos, 100);
        assert!((rec.qual - 50.0).abs() < 1e-4);
        assert_eq!(rec.titv, TiTvClass::Transition);
        assert!((rec.af.unwrap() - 0.35).abs() < 1e-4);
        assert_eq!(rec.gene.as_deref(), Some("BRCA1"));
        assert_eq!(rec.rsid.as_deref(), Some("rs1"));
        assert!(rec.pass);
    }

    #[test]
    fn failing_filter_is_excluded_unless_requested() {
        let line = b"1\t5\t.\tA\tG\t50\tweak_evidence;panel_of_normals\t.";
        assert!(matches!(parse_vcf_line(line, &ctx(None), false), Some(Line::Filtered)));
        assert!(matches!(parse_vcf_line(line, &ctx(None), true), Some(Line::Record(_))));
    }

    #[test]
    fn reference_blocks_and_hom_ref_are_not_variants() {
        for line in [
            &b"1\t5\t.\tA\t<NON_REF>\t.\t.\tEND=99\tGT\t0/0"[..],
            b"1\t5\t.\tA\t.\t50\tPASS\t.",
            b"1\t5\t.\tA\tG\t50\tPASS\t.\tGT\t0/0",
        ] {
            assert!(matches!(parse_vcf_line(line, &ctx(Some(0)), false), Some(Line::NonVariant)));
        }
    }

    #[test]
    fn symbolic_and_multiallelic_alts_are_not_indels() {
        assert_eq!(record(b"1\t5\t.\tA\t<DEL>\t50\tPASS\tSVTYPE=DEL").titv, TiTvClass::Other);
        assert_eq!(record(b"1\t5\t.\tA\tG,T\t50\tPASS\t.").titv, TiTvClass::Transition);
        assert_eq!(record(b"1\t5\t.\tAT\tAG,A\t50\tPASS\t.").titv, TiTvClass::Transversion);
    }

    #[test]
    fn allele_fraction_prefers_the_sample_column() {
        // INFO/AF is a population frequency here; the tumour VAF is in FORMAT.
        let r = record(b"1\t5\t.\tA\tG\t50\tPASS\tAF=0.0001\tGT:AD:AF\t0/1:70,30:0.31");
        assert!((r.af.unwrap() - 0.31).abs() < 1e-6);
        let r = record(b"1\t5\t.\tA\tG\t50\tPASS\tAF=0.0001\tGT:AD\t0/1:70,30");
        assert!((r.af.unwrap() - 0.30).abs() < 1e-6);
        assert_eq!(r.gt, Some([Some(0), Some(1)]));
    }

    #[test]
    fn annotation_uses_the_most_severe_transcript() {
        let r = record(
            b"1\t5\t.\tA\tG\t50\tPASS\tANN=G|intron_variant|MODIFIER|AAA|x,G|stop_gained|HIGH|TP53|x",
        );
        assert_eq!(r.impact, Some(Impact::High));
        assert_eq!(r.gene.as_deref(), Some("TP53"));
    }

    #[test]
    fn csq_layout_comes_from_the_header() {
        let l = parse_csq_layout(
            br#"##INFO=<ID=CSQ,Number=.,Type=String,Description="VEP. Format: Allele|SYMBOL|Consequence|IMPACT">"#,
        )
        .unwrap();
        assert_eq!((l.symbol, l.impact), (1, 3));
    }

    #[test]
    fn tumour_column_is_found() {
        let n = vec!["NORMAL".to_string(), "TUMOR".to_string()];
        assert_eq!(select_sample(&n, None, None).unwrap(), Some(1));
        assert_eq!(select_sample(&n, Some("NORMAL"), None).unwrap(), Some(0));
        assert_eq!(select_sample(&n, None, Some("NORMAL")).unwrap(), Some(0));
        assert!(select_sample(&n, None, Some("nope")).is_err());
        assert_eq!(select_sample(&[], None, None).unwrap(), None);
    }
}
