//! Sample context from the first records of each input file: species, genome
//! build, assay and a suggested preset.

use std::collections::HashSet;
use std::path::Path;

use biomics_core::normalize_chrom;
use biomics_core::parse::{ByteLines, TabFields};
use serde::{Deserialize, Serialize};

/// Bytes read from the start of each file.
const HEAD_BYTES: usize = 4 << 20;

/// Maximum VCF or BED records to scan.
const MAX_RECORDS: usize = 10_000;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum DetectedSpecies {
    Human,
    Mouse,
    /// `Chr1`-style names, as in Arabidopsis and rice.
    Plant,
    Unknown,
}

impl DetectedSpecies {
    pub fn as_str(&self) -> &'static str {
        match self {
            DetectedSpecies::Human => "human",
            DetectedSpecies::Mouse => "mouse",
            DetectedSpecies::Plant => "plant",
            DetectedSpecies::Unknown => "unknown",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum DetectedAssay {
    WholeGenomeSeq,
    WholeExomeSeq,
    WholeGenomeBisulfite,
    ReducedRepresentationBisulfite,
    Unknown,
}

impl DetectedAssay {
    pub fn as_str(&self) -> &'static str {
        match self {
            DetectedAssay::WholeGenomeSeq => "WGS",
            DetectedAssay::WholeExomeSeq => "WES",
            DetectedAssay::WholeGenomeBisulfite => "WGBS",
            DetectedAssay::ReducedRepresentationBisulfite => "RRBS",
            DetectedAssay::Unknown => "unknown",
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PresetSuggestion {
    /// Value for `--preset`.
    pub preset: String,
    pub reason: String,
}

/// Best guess from file headers and leading records.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SampleContext {
    pub species: DetectedSpecies,
    /// From the length of chromosome 1 in the VCF header, e.g. "GRCh38".
    pub genome_build: Option<String>,
    pub genomics_assay: Option<DetectedAssay>,
    pub epigenomics_assay: Option<DetectedAssay>,
    /// The VCF contains a tumor/normal pair or somatic calls.
    pub somatic: bool,
    pub suggested_preset: Option<PresetSuggestion>,
    pub warnings: Vec<String>,
}

struct VcfScan {
    species: DetectedSpecies,
    build: Option<&'static str>,
    assay: DetectedAssay,
    somatic: bool,
}

struct BedScan {
    species: DetectedSpecies,
    assay: DetectedAssay,
}

/// Scan the given files. Never fails: a file that cannot be read adds a warning.
pub fn detect_sample_context(
    vcf: Option<&Path>,
    tsv: Option<&Path>,
    bed: Option<&Path>,
    atac: Option<&Path>,
) -> SampleContext {
    let mut warnings = Vec::new();
    let mut head = |path: Option<&Path>| {
        let path = path?;
        match biomics_core::read_head(path, HEAD_BYTES) {
            Ok(mut data) => {
                // The last line may be cut off.
                if data.len() >= HEAD_BYTES {
                    data.truncate(data.iter().rposition(|b| *b == b'\n').map_or(0, |i| i + 1));
                }
                Some(data)
            }
            Err(e) => {
                warnings.push(format!("Cannot scan '{}': {e:#}", path.display()));
                None
            }
        }
    };
    let vcf_scan = head(vcf).map(|d| scan_vcf(&d));
    let bed_scan = head(bed).map(|d| scan_bed(&d));
    let n_samples = head(tsv).and_then(|d| {
        let header = ByteLines::new(&d).find(|l| !l.is_empty() && l[0] != b'#')?;
        Some(TabFields::new(header).count() - 1)
    });

    let known = |s: DetectedSpecies| (s != DetectedSpecies::Unknown).then_some(s);
    let vcf_species = vcf_scan.as_ref().and_then(|v| known(v.species));
    let bed_species = bed_scan.as_ref().and_then(|b| known(b.species));
    if let (Some(v), Some(b)) = (vcf_species, bed_species) {
        if v != b {
            warnings.push(format!(
                "Species mismatch: the VCF looks like {}, the BED file like {}",
                v.as_str(),
                b.as_str()
            ));
        }
    }
    if n_samples == Some(1) {
        warnings.push("A single expression sample: differential expression is not possible".into());
    }

    let species = vcf_species.or(bed_species).unwrap_or(DetectedSpecies::Unknown);
    let somatic = vcf_scan.as_ref().is_some_and(|v| v.somatic);
    let epigenomics_assay = bed_scan.as_ref().map(|b| b.assay);
    let suggest = |preset: &str, reason: &str| {
        Some(PresetSuggestion { preset: preset.into(), reason: reason.into() })
    };
    let suggested_preset = if species == DetectedSpecies::Plant {
        suggest("plant", "plant-style chromosome names")
    } else if somatic {
        suggest("cancer", "the VCF contains somatic calls or a tumor/normal pair")
    } else if vcf.is_none() && bed.is_none() && atac.is_some() {
        suggest("atac", "ATAC-seq peaks without a VCF or methylation file")
    } else if vcf.is_none() && epigenomics_assay == Some(DetectedAssay::WholeGenomeBisulfite) {
        suggest("wgbs", "dense, evenly spaced CpG sites")
    } else if vcf.is_none() && bed.is_none() && tsv.is_some() {
        suggest("rna-seq", "expression data only")
    } else {
        None
    };

    SampleContext {
        species,
        genome_build: vcf_scan.as_ref().and_then(|v| v.build).map(str::to_string),
        genomics_assay: vcf_scan.as_ref().map(|v| v.assay),
        epigenomics_assay,
        somatic,
        suggested_preset,
        warnings,
    }
}

fn scan_vcf(data: &[u8]) -> VcfScan {
    // Length of chromosome 1 → build.
    const BUILDS: [(&str, &str, DetectedSpecies); 4] = [
        ("248956422", "GRCh38", DetectedSpecies::Human),
        ("249250621", "GRCh37", DetectedSpecies::Human),
        ("195471971", "GRCm38", DetectedSpecies::Mouse),
        ("195154279", "GRCm39", DetectedSpecies::Mouse),
    ];
    const CODING: [&str; 5] = [
        "missense_variant",
        "synonymous_variant",
        "stop_gained",
        "frameshift_variant",
        "inframe_",
    ];
    let mut build = None;
    let mut somatic = false;
    let mut chroms = HashSet::new();
    let (mut annotated, mut coding, mut n) = (0u32, 0u32, 0usize);

    for line in ByteLines::new(data) {
        let Ok(line) = std::str::from_utf8(line) else { continue };
        if let Some(contig) = line.strip_prefix("##contig=<") {
            let field = |key: &str| {
                contig.trim_end_matches('>').split(',').find_map(|f| f.strip_prefix(key))
            };
            if let Some(id) = field("ID=") {
                chroms.insert(id.to_string());
                if normalize_chrom(id) == "1" {
                    build = BUILDS.iter().find(|b| Some(b.0) == field("length="));
                }
            }
        } else if line.starts_with("##") {
            let l = line.to_ascii_lowercase();
            somatic |= l.starts_with("##tumor_sample=") || l.starts_with("##info=<id=somatic,");
        } else if line.starts_with('#') {
            let names: Vec<String> = line.split('\t').skip(9).map(str::to_ascii_lowercase).collect();
            somatic |= names.iter().any(|n| n.contains("tumor") || n.contains("tumour"));
        } else if !line.is_empty() {
            n += 1;
            if n > MAX_RECORDS {
                break;
            }
            let mut fields = line.split('\t');
            chroms.insert(fields.next().unwrap_or("").to_string());
            let info = fields.nth(6).unwrap_or("");
            if ["CSQ=", "ANN=", "BCSQ="].iter().any(|k| info.contains(k)) {
                annotated += 1;
                coding += u32::from(CODING.iter().any(|c| info.contains(c)));
            }
        }
    }

    // About 1 % of the genome is coding, but most of an exome capture is.
    let assay = match (annotated, f64::from(coding) / f64::from(annotated.max(1))) {
        (100.., 0.2..) => DetectedAssay::WholeExomeSeq,
        (100.., ..0.05) => DetectedAssay::WholeGenomeSeq,
        _ => DetectedAssay::Unknown,
    };
    VcfScan {
        species: build.map_or_else(|| species_from_names(&chroms), |b| b.2),
        build: build.map(|b| b.1),
        assay,
        somatic,
    }
}

fn scan_bed(data: &[u8]) -> BedScan {
    let mut chroms = HashSet::new();
    let mut last: Option<(&str, u64)> = None;
    let mut gaps = Vec::new();
    let mut n = 0;
    for line in ByteLines::new(data) {
        let Ok(line) = std::str::from_utf8(line) else { continue };
        let mut fields = line.split('\t');
        let (Some(chrom), Some(Ok(start))) = (fields.next(), fields.next().map(str::parse::<u64>))
        else {
            continue;
        };
        n += 1;
        if n > MAX_RECORDS {
            break;
        }
        chroms.insert(chrom.to_string());
        if let Some((c, s)) = last {
            if c == chrom && start > s {
                gaps.push(start - s);
            }
        }
        last = Some((chrom, start));
    }

    // Whole-genome data hits nearly every CpG (about one per 100 bp); RRBS has
    // dense clusters far apart; arrays are sparse throughout.
    let assay = if gaps.len() < 1000 {
        DetectedAssay::Unknown
    } else {
        gaps.sort_unstable();
        let (median, p95) = (gaps[gaps.len() / 2], gaps[gaps.len() * 95 / 100]);
        match (median, p95) {
            (..=150, ..=1500) => DetectedAssay::WholeGenomeBisulfite,
            (..=60, _) => DetectedAssay::ReducedRepresentationBisulfite,
            _ => DetectedAssay::Unknown,
        }
    };
    BedScan { species: species_from_names(&chroms), assay }
}

/// Species from chromosome names alone. In a sorted file the leading records
/// often cover chromosome 1 only, which says nothing.
fn species_from_names(chroms: &HashSet<String>) -> DetectedSpecies {
    if chroms.iter().any(|c| c.strip_prefix("Chr").is_some_and(|r| r.parse::<u32>().is_ok())) {
        return DetectedSpecies::Plant;
    }
    let numbers: HashSet<u32> = chroms.iter().filter_map(|c| normalize_chrom(c).parse().ok()).collect();
    let sex = chroms.iter().any(|c| normalize_chrom(c) == "X");
    match numbers.iter().max() {
        Some(22) => DetectedSpecies::Human,
        Some(19) if numbers.len() == 19 && sex => DetectedSpecies::Mouse,
        _ => DetectedSpecies::Unknown,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_sorted_human_file_is_not_taken_for_mouse() {
        let head = b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
chr1\t100\t.\tA\tG\t50\tPASS\t.\n";
        assert_eq!(scan_vcf(head).species, DetectedSpecies::Unknown);
        let with_contig =
            [b"##contig=<ID=chr1,length=248956422>\n".as_slice(), head.as_slice()].concat();
        let s = scan_vcf(&with_contig);
        assert_eq!((s.species, s.build), (DetectedSpecies::Human, Some("GRCh38")));
    }

    #[test]
    fn exomes_are_recognised_by_their_annotation() {
        let vcf = |csq: &str| -> String {
            (0..200).map(|i| format!("1\t{i}\t.\tA\tG\t50\tPASS\tANN=G|{csq}|x\n")).collect()
        };
        assert_eq!(scan_vcf(vcf("missense_variant").as_bytes()).assay, DetectedAssay::WholeExomeSeq);
        assert_eq!(scan_vcf(vcf("intron_variant").as_bytes()).assay, DetectedAssay::WholeGenomeSeq);
    }

    #[test]
    fn tumor_normal_pairs_suggest_the_cancer_preset() {
        let s = scan_vcf(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\tTUMOR\n");
        assert!(s.somatic);
    }

    #[test]
    fn bisulfite_assays_differ_in_spacing() {
        let bed = |gap: &dyn Fn(u64) -> u64| -> String {
            let mut pos = 0;
            (0..3000)
                .map(|i| {
                    pos += gap(i);
                    format!("chr1\t{pos}\t{}\t50\n", pos + 1)
                })
                .collect()
        };
        let assay = |s: String| scan_bed(s.as_bytes()).assay;
        assert_eq!(assay(bed(&|_| 90)), DetectedAssay::WholeGenomeBisulfite);
        let rrbs = |i: u64| if i.is_multiple_of(12) { 9000 } else { 14 };
        assert_eq!(assay(bed(&rrbs)), DetectedAssay::ReducedRepresentationBisulfite);
        assert_eq!(assay(bed(&|_| 4000)), DetectedAssay::Unknown);
    }
}
