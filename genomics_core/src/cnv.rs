use ahash::AHashMap;
use serde::{Deserialize, Serialize};

use biomics_core::parse::{info_value_bytes, parse_f32, parse_u64, ByteLines, TabFields};

/// Copy-number state classification.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum CnvClass {
    /// CN = 0: homozygous deletion.
    HomozygousDeletion,
    /// CN = 1: heterozygous deletion (loss of one copy).
    HeterozygousDeletion,
    /// CN = 2: diploid reference state.
    Diploid,
    /// CN 3–4: low-level amplification.
    LowAmplification,
    /// CN >= 5: high-level amplification.
    HighAmplification,
}

impl CnvClass {
    pub fn from_cn(cn: f32) -> Self {
        if cn < 0.5 {
            CnvClass::HomozygousDeletion
        } else if cn < 1.5 {
            CnvClass::HeterozygousDeletion
        } else if cn < 2.5 {
            CnvClass::Diploid
        } else if cn < 4.5 {
            CnvClass::LowAmplification
        } else {
            CnvClass::HighAmplification
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            CnvClass::HomozygousDeletion => "homdel",
            CnvClass::HeterozygousDeletion => "hetdel",
            CnvClass::Diploid => "diploid",
            CnvClass::LowAmplification => "lowamp",
            CnvClass::HighAmplification => "highamp",
        }
    }
}

/// A copy-number variant extracted from VCF CN/CNA/CNVTYPE INFO fields.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CnvRecord {
    pub chrom: String,
    pub start: u64,
    pub end: u64,
    pub copy_number: f32,
    pub class: CnvClass,
    /// Gene(s) overlapping this CNV segment, if annotated in INFO.
    pub gene: Option<String>,
    /// Log2 ratio (log2(CN/2)), if available from LOG2 INFO field.
    pub log2_ratio: Option<f32>,
}

impl CnvRecord {
    pub fn length(&self) -> u64 {
        self.end.saturating_sub(self.start)
    }
}

/// Per-chromosome CNV burden summary.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct ChromCnvStats {
    pub total_segments: u64,
    pub deleted_bp: u64,
    pub amplified_bp: u64,
    pub diploid_bp: u64,
    /// Mean copy number weighted by segment length.
    pub mean_copy_number: f64,
}

/// Copy-number summary for the whole sample.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct CnvSummary {
    pub total_segments: u64,
    pub homdel_count: u64,
    pub hetdel_count: u64,
    pub diploid_count: u64,
    pub lowamp_count: u64,
    pub highamp_count: u64,
    pub total_deleted_bp: u64,
    pub total_amplified_bp: u64,
    pub per_chrom: AHashMap<String, ChromCnvStats>,
    /// High-priority amplifications: CN >= 5, includes gene name.
    pub driver_amplifications: Vec<CnvRecord>,
    /// High-priority deletions: homozygous, includes gene name.
    pub driver_deletions: Vec<CnvRecord>,
    /// Estimated ploidy (weighted mean CN across all segments).
    pub estimated_ploidy: f64,
    /// Fraction altered (deleted + amplified) of the genome, or of the listed
    /// segments when the genome length is unknown.
    pub fraction_genome_altered: f64,
    /// Genome length used as the denominator, if known.
    #[serde(default)]
    pub genome_bp: Option<u64>,
}

/// Extract a CNV record from a VCF line.
///
/// Copy number is taken from the first source that has it:
/// 1. INFO `CN`, `CNA` or `TCN`;
/// 2. FORMAT `CN` or `TCN` of the first sample (GATK gCNV, PURPLE, FACETS);
/// 3. a log2 ratio in INFO `LOG2`, `RATIO` or `FOLD_CHANGE_LOG` (CNVkit);
/// 4. `SVTYPE` together with the genotype: a homozygous `DEL` is 0 copies,
///    a heterozygous one 1, and `DUP` 3 or 4.
pub fn parse_cnv_from_vcf_line(line: &[u8]) -> Option<CnvRecord> {
    let mut fields = TabFields::new(line);

    let chrom_b = fields.next()?;
    // POS must not go through f32: it only holds integers exactly up to 2^24.
    let start = parse_u64(fields.next()?)?;
    let _ = fields.next()?; // ID
    let _ = fields.next()?; // REF
    let alt = fields.next()?;
    let _ = fields.next()?; // QUAL
    let _ = fields.next()?; // FILTER
    let info = fields.next().unwrap_or(b".");
    let format = fields.next().unwrap_or(b"");
    let sample = fields.next().unwrap_or(b"");
    let format_value = |key: &[u8]| -> Option<&[u8]> {
        let i = format.split(|&b| b == b':').position(|k| k == key)?;
        sample.split(|&b| b == b':').nth(i)
    };

    let svtype = info_value_bytes(info, b"SVTYPE")
        .or_else(|| info_value_bytes(info, b"CNVTYPE"))
        .or_else(|| alt.strip_prefix(b"<").and_then(|a| a.strip_suffix(b">")))
        .map(|sv| sv.split(|&b| b == b':').next().unwrap_or(sv));
    let has_cnv_svtype =
        svtype.is_some_and(|sv| matches!(sv, b"CNV" | b"DEL" | b"DUP" | b"GAIN" | b"LOSS"));

    let log2_ratio = info_value_bytes(info, b"LOG2")
        .or_else(|| info_value_bytes(info, b"RATIO"))
        .or_else(|| info_value_bytes(info, b"FOLD_CHANGE_LOG"))
        .and_then(parse_f32);

    let cn_opt = [&b"CN"[..], b"CNA", b"TCN"]
        .iter()
        .find_map(|k| info_value_bytes(info, k).and_then(parse_f32))
        .or_else(|| {
            [&b"CN"[..], b"TCN"].iter().find_map(|k| format_value(k).and_then(parse_f32))
        })
        .filter(|cn| cn.is_finite() && *cn >= 0.0);

    if cn_opt.is_none() && !has_cnv_svtype {
        return None;
    }

    let copy_number = cn_opt
        .or_else(|| log2_ratio.map(|l| 2.0 * l.exp2()))
        .unwrap_or_else(|| {
            // Copies of the ALT allele; an absent genotype means one.
            let alt_copies = format_value(b"GT")
                .map(|gt| {
                    gt.split(|b| matches!(b, b'/' | b'|'))
                        .filter(|a| !matches!(*a, b"0" | b"."))
                        .count() as f32
                })
                .unwrap_or(1.0);
            match svtype {
                Some(b"DUP") | Some(b"GAIN") => 2.0 + alt_copies,
                Some(b"DEL") | Some(b"LOSS") => (2.0 - alt_copies).max(0.0),
                _ => 2.0,
            }
        });

    let end = info_value_bytes(info, b"END")
        .and_then(parse_u64)
        .or_else(|| {
            let len = info_value_bytes(info, b"SVLEN")?;
            parse_u64(len.strip_prefix(b"-").unwrap_or(len)).map(|l| start + l)
        })
        .unwrap_or(start + 1);

    let gene = info_value_bytes(info, b"GENE")
        .or_else(|| info_value_bytes(info, b"Gene"))
        .and_then(|v| std::str::from_utf8(v).ok().map(|s| s.to_string()));

    let chrom = std::str::from_utf8(chrom_b).ok()?.to_string();

    Some(CnvRecord {
        chrom,
        start,
        end,
        copy_number,
        class: CnvClass::from_cn(copy_number),
        gene,
        log2_ratio,
    })
}

/// Length of the assembled chromosomes (1–22, X, Y) in the `##contig` header.
///
/// `None` when the header does not give lengths.
pub fn genome_size_from_header(path: &std::path::Path) -> anyhow::Result<Option<u64>> {
    let head = biomics_core::read_head(path, 4 << 20)?;
    Ok(genome_size(&head))
}

fn genome_size(head: &[u8]) -> Option<u64> {
    let total: u64 = ByteLines::new(head)
        .take_while(|l| l.starts_with(b"#"))
        .filter_map(|l| {
            let body = l.strip_prefix(b"##contig=<")?;
            let body = body.strip_suffix(b">").unwrap_or(body);
            let get = |key: &[u8]| body.split(|&b| b == b',').find_map(|kv| kv.strip_prefix(key));
            let id = std::str::from_utf8(get(b"ID=")?).ok()?;
            let id = biomics_core::normalize_chrom(id);
            let main = matches!(id, "X" | "Y")
                || id.parse::<u8>().is_ok_and(|n| (1..=22).contains(&n));
            if main { get(b"length=").and_then(parse_u64) } else { None }
        })
        .sum();
    (total > 0).then_some(total)
}

/// Parse all CNV records from a VCF file, ignoring non-CNV lines.
pub fn parse_cnv_vcf(path: &std::path::Path) -> anyhow::Result<Vec<CnvRecord>> {
    let data = biomics_core::open_input(path)?;
    let mut records = Vec::with_capacity(data.len() / 300);

    for line in ByteLines::new(&data) {
        if line.is_empty() || line[0] == b'#' {
            continue;
        }
        if let Some(rec) = parse_cnv_from_vcf_line(line) {
            records.push(rec);
        }
    }

    log::info!(
        "Parsed {} CNV segments from '{}'",
        records.len(),
        path.display()
    );
    Ok(records)
}

/// Compute a `CnvSummary` from a slice of `CnvRecord`s.
///
/// Many callers list only the altered segments. Give `genome_bp` (see
/// [`genome_size_from_header`]) so that the rest of the genome counts as
/// diploid; without it, ploidy and altered fraction refer to the listed
/// segments only.
pub fn summarize_cnv(records: &[CnvRecord], genome_bp: Option<u64>) -> CnvSummary {
    let mut summary = CnvSummary::default();
    let mut total_bp = 0u64;
    let mut weighted_cn_sum = 0.0f64;

    let mut per_chrom: AHashMap<String, ChromCnvStats> = AHashMap::new();

    for rec in records {
        summary.total_segments += 1;
        let bp = rec.length();
        total_bp += bp;
        weighted_cn_sum += rec.copy_number as f64 * bp as f64;

        let stats = per_chrom.entry(rec.chrom.clone()).or_default();
        stats.total_segments += 1;
        stats.mean_copy_number += rec.copy_number as f64 * bp as f64;

        match rec.class {
            CnvClass::HomozygousDeletion => {
                summary.homdel_count += 1;
                summary.total_deleted_bp += bp;
                stats.deleted_bp += bp;
                if rec.gene.is_some() {
                    summary.driver_deletions.push(rec.clone());
                }
            }
            CnvClass::HeterozygousDeletion => {
                summary.hetdel_count += 1;
                summary.total_deleted_bp += bp;
                stats.deleted_bp += bp;
            }
            CnvClass::Diploid => {
                summary.diploid_count += 1;
                stats.diploid_bp += bp;
            }
            CnvClass::LowAmplification => {
                summary.lowamp_count += 1;
                summary.total_amplified_bp += bp;
                stats.amplified_bp += bp;
            }
            CnvClass::HighAmplification => {
                summary.highamp_count += 1;
                summary.total_amplified_bp += bp;
                stats.amplified_bp += bp;
                if rec.gene.is_some() {
                    summary.driver_amplifications.push(rec.clone());
                }
            }
        }
    }

    // Finalize per-chrom means
    for stats in per_chrom.values_mut() {
        let bp = stats.deleted_bp + stats.amplified_bp + stats.diploid_bp;
        stats.mean_copy_number = if bp > 0 { stats.mean_copy_number / bp as f64 } else { 2.0 };
    }

    // Genome not covered by any segment is diploid.
    if let Some(genome) = genome_bp {
        weighted_cn_sum += 2.0 * genome.saturating_sub(total_bp) as f64;
        total_bp = total_bp.max(genome);
        summary.genome_bp = Some(genome);
    }

    summary.per_chrom = per_chrom;
    summary.estimated_ploidy = if total_bp > 0 {
        weighted_cn_sum / total_bp as f64
    } else {
        2.0
    };
    summary.fraction_genome_altered = if total_bp > 0 {
        (summary.total_deleted_bp + summary.total_amplified_bp) as f64 / total_bp as f64
    } else {
        0.0
    };

    // Keep top driver events
    summary.driver_amplifications.sort_by(|a, b| {
        b.copy_number
            .partial_cmp(&a.copy_number)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    summary.driver_amplifications.truncate(50);
    summary.driver_deletions.truncate(50);

    summary
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parse(line: &str) -> CnvRecord {
        parse_cnv_from_vcf_line(line.as_bytes()).expect("CNV record")
    }

    #[test]
    fn positions_above_16_million_are_exact() {
        let r = parse("1\t123456789\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=123456999;CN=1");
        assert_eq!((r.start, r.end, r.length()), (123_456_789, 123_456_999, 210));
    }

    #[test]
    fn copy_number_comes_from_the_format_column() {
        let r = parse("1\t100\t.\tN\t<CNV>\t.\tPASS\tEND=200\tGT:CN:NP\t1:6:12");
        assert_eq!(r.class, CnvClass::HighAmplification);
        let r = parse("1\t100\t.\tN\t.\t.\tPASS\tEND=200\tTCN\t2");
        assert_eq!(r.class, CnvClass::Diploid);
    }

    #[test]
    fn genotype_and_log2_fill_in_a_missing_copy_number() {
        let hom = parse("1\t100\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;SVLEN=-50\tGT\t1/1");
        assert_eq!((hom.copy_number, hom.end), (0.0, 150));
        let het = parse("1\t100\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=150\tGT\t0/1");
        assert_eq!(het.copy_number, 1.0);
        let dup = parse("1\t100\t.\tN\t<DUP:TANDEM>\t.\tPASS\tEND=150\tGT\t1/1");
        assert_eq!(dup.copy_number, 4.0);
        let kit = parse("1\t100\t.\tN\t<DUP>\t.\t.\tSVTYPE=DUP;END=150;FOLD_CHANGE_LOG=2\tGT\t0/1");
        assert_eq!(kit.copy_number, 8.0);
    }

    #[test]
    fn small_variants_are_not_copy_number_calls() {
        assert!(parse_cnv_from_vcf_line(b"1\t100\t.\tA\tT\t50\tPASS\tAF=0.5\tGT\t0/1").is_none());
    }

    #[test]
    fn unlisted_genome_counts_as_diploid() {
        let head = b"##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n##contig=<ID=chrUn_1,length=9000>\n#CHROM\n";
        assert_eq!(genome_size(head), Some(1000));
        let r = [parse("chr1\t100\t.\tN\t<DEL>\t.\tPASS\tEND=200;CN=1")];
        let s = summarize_cnv(&r, Some(1000));
        assert!((s.fraction_genome_altered - 0.1).abs() < 1e-9);
        assert!((s.estimated_ploidy - 1.9).abs() < 1e-9);
        // Without a genome length only the listed segment counts.
        assert_eq!(summarize_cnv(&r, None).fraction_genome_altered, 1.0);
    }

    #[test]
    fn chromosome_mean_is_weighted_by_length() {
        let r = [
            parse("1\t0\t.\tN\t<CNV>\t.\t.\tEND=900;CN=2"),
            parse("1\t900\t.\tN\t<CNV>\t.\t.\tEND=1000;CN=12"),
        ];
        assert!((summarize_cnv(&r, None).per_chrom["1"].mean_copy_number - 3.0).abs() < 1e-9);
    }
}
