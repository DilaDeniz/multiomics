//! WebAssembly bindings for the multiomics analysis engine.
//!
//! The statistics come from the same crates as the command-line tool. Those
//! crates read files by path, which a browser cannot do, so the parsers are
//! compiled into this crate from the very same source files, and
//! `biomics_core::open_input` as they see it reads from memory ([`memory`]).
//! Nothing outside this directory knows about WebAssembly.

// The included parsers import from `biomics_core`; let them find this crate.
extern crate self as biomics_core;

pub use memory::{open_input, read_head};
pub use real_core::{normalize_chrom, parse};

#[path = "../../epigenomics_core/src/bed.rs"]
mod bed;
#[path = "../../cli/src/context_detect.rs"]
#[allow(dead_code)] // labels for the HTML report
mod context_detect;
mod memory;
#[path = "../../transcriptomics_core/src/tsv.rs"]
mod tsv;
#[path = "../../genomics_core/src/vcf.rs"]
#[allow(dead_code)]
mod vcf;

/// What the included parsers expect in their own crates.
mod types {
    pub use epigenomics_core::MethylationRecord;
    pub use genomics_core::{Impact, TiTvClass, VariantRecord};
    pub use transcriptomics_core::GeneRecord;
}
use genomics_core::alleles;

use std::path::Path;

use anyhow::Result;
use context_detect::{detect_sample_context, DetectedAssay, DetectedSpecies, SampleContext};
use epigenomics_core::{EpigenomicsAccum, EpigenomicsSummary};
use genomics_core::cancer::compute_tmb;
use genomics_core::{GenomicsAccum, GenomicsSummary};
use integration_layer::{run_integration_with, IntegrationOptions, IntegrationSummary, Modalities};
use real_core::BatchAccum;
use serde::Serialize;
use transcriptomics_core::{differential_expression, TranscriptomicsAccum, TranscriptomicsSummary};
use wasm_bindgen::prelude::*;

/// Names under which the files are held in memory; they show up in errors.
const VCF: &str = "VCF file";
const TSV: &str = "expression file";
const BED: &str = "methylation file";

fn fold<A: BatchAccum>(records: &[A::Record]) -> Result<A::Summary> {
    let mut acc = A::default();
    for r in records {
        acc.process(r)?;
    }
    acc.finalize()
}

fn genomics(ctx: &SampleContext, genome_mb: Option<f64>) -> Result<GenomicsSummary> {
    let parsed = vcf::parse_vcf_with(Path::new(VCF), &Default::default())?;
    let mut g = fold::<GenomicsAccum>(&parsed.records)?;
    g.n_filtered = parsed.n_filtered;
    g.n_non_variant = parsed.n_non_variant;
    g.sample = parsed.sample;
    let (mb, source) = match (genome_mb, ctx.genomics_assay) {
        (Some(mb), _) => (mb, "chosen"),
        (None, Some(DetectedAssay::WholeExomeSeq)) => (35.0, "exome (detected)"),
        (None, Some(DetectedAssay::WholeGenomeSeq)) => (2800.0, "genome (detected)"),
        _ => (2800.0, "genome (assumed)"),
    };
    if ctx.species != DetectedSpecies::Plant || genome_mb.is_some() {
        g.tmb = Some(compute_tmb(g.total_variants, mb, source));
    }
    Ok(g)
}

/// Expects TPM or similar; the first half of the samples is the control group.
fn transcriptomics() -> Result<TranscriptomicsSummary> {
    let (records, names) = tsv::parse_tsv(Path::new(TSV))?;
    let mut t = fold::<TranscriptomicsAccum>(&records)?;
    let n = names.len();
    if n >= 2 {
        let groups: [Vec<usize>; 2] = [(0..n.div_ceil(2)).collect(), (n.div_ceil(2)..n).collect()];
        let replicated = groups.iter().all(|g| g.len() >= 2);
        t.diff_expr = Some(differential_expression(&records, &groups[0], &groups[1]));
        t.de_method =
            Some(if replicated { "Welch t-test" } else { "fold change only (no replicates)" }.into());
        t.de_groups = Some(groups.map(|g| g.iter().map(|&i| names[i].clone()).collect()));
    }
    t.sample_count = n;
    t.sample_names = names;
    Ok(t)
}

fn epigenomics() -> Result<EpigenomicsSummary> {
    fold::<EpigenomicsAccum>(&bed::parse_bed(Path::new(BED))?)
}

#[derive(Serialize)]
struct Analysis {
    #[serde(skip_serializing_if = "Option::is_none")]
    genomics: Option<GenomicsSummary>,
    #[serde(skip_serializing_if = "Option::is_none")]
    transcriptomics: Option<TranscriptomicsSummary>,
    #[serde(skip_serializing_if = "Option::is_none")]
    epigenomics: Option<EpigenomicsSummary>,
    integration: IntegrationSummary,
    sample_context: SampleContext,
}

fn analyze(vcf: &[u8], tsv: &[u8], bed: &[u8], genome_mb: Option<f64>) -> Result<Analysis> {
    let _files = memory::hold([(VCF, vcf), (TSV, tsv), (BED, bed)])?;
    let given = |name: &'static str, data: &[u8]| (!data.is_empty()).then(|| Path::new(name));
    let (has_vcf, has_tsv, has_bed) = (given(VCF, vcf), given(TSV, tsv), given(BED, bed));
    if has_vcf.or(has_tsv).or(has_bed).is_none() {
        anyhow::bail!("no input, or all files are empty");
    }
    let ctx = detect_sample_context(has_vcf, has_tsv, has_bed, None);
    let g = has_vcf.map(|_| genomics(&ctx, genome_mb)).transpose()?;
    let t = has_tsv.map(|_| transcriptomics()).transpose()?;
    let e = has_bed.map(|_| epigenomics()).transpose()?;
    let modalities =
        Modalities { genomics: g.as_ref(), transcriptomics: t.as_ref(), epigenomics: e.as_ref() };
    let integration = run_integration_with(modalities, &IntegrationOptions::default())?;
    Ok(Analysis { genomics: g, transcriptomics: t, epigenomics: e, integration, sample_context: ctx })
}

fn to_json<T: Serialize>(result: Result<T>) -> String {
    let json = result.and_then(|v| Ok(serde_json::to_string(&v)?));
    json.unwrap_or_else(|e| serde_json::json!({ "error": format!("{e:#}") }).to_string())
}

/// Version of this build.
#[wasm_bindgen]
pub fn get_version() -> String {
    env!("CARGO_PKG_VERSION").to_string()
}

/// Analyse up to three files, plain or gzip-compressed. An empty array means
/// "not supplied". `genome_mb` is the sequenced territory for the tumor
/// mutational burden; without it, it is guessed from the VCF.
///
/// Returns JSON with the keys `genomics`, `transcriptomics`, `epigenomics`,
/// `integration` and `sample_context`, or `{"error": "..."}`.
#[wasm_bindgen]
pub fn analyze_all(vcf: &[u8], tsv: &[u8], bed: &[u8], genome_mb: Option<f64>) -> String {
    to_json(analyze(vcf, tsv, bed, genome_mb))
}

/// Analyse a VCF file. Returns JSON, or `{"error": "..."}`.
#[wasm_bindgen]
pub fn analyze_genomics(data: &[u8]) -> String {
    to_json(analyze(data, &[], &[], None).map(|a| a.genomics))
}

/// Analyse an expression matrix (TPM). Returns JSON, or `{"error": "..."}`.
#[wasm_bindgen]
pub fn analyze_transcriptomics(data: &[u8]) -> String {
    to_json(analyze(&[], data, &[], None).map(|a| a.transcriptomics))
}

/// Analyse a methylation file. Returns JSON, or `{"error": "..."}`.
#[wasm_bindgen]
pub fn analyze_epigenomics(data: &[u8]) -> String {
    to_json(analyze(&[], &[], data, None).map(|a| a.epigenomics))
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::Value;

    const VCF_TEXT: &str = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
        chr1\t100\t.\tC\tT\t50\tPASS\t.\nchr1\t200\t.\tC\tCA,T\t50\tPASS\t.\nchr1\t300\t.\tC\tG\t50\tLowQual\t.\n";
    const TSV_TEXT: &str = "gene_id\tA\tB\tC\tD\nCD274\t1\t2\t30\t40\nB2M\t50\t60\t5\t4\nACTB\t100\t100\t100\t100\n";
    const BED_TEXT: &str = "chr1\t100\t101\t0.5\nchr1\t200\t201\t0.9\n";

    fn json(s: &str) -> Value {
        serde_json::from_str(s).unwrap()
    }

    /// Whatever the command-line tool computes from a file, the browser
    /// must compute from the same bytes.
    #[test]
    fn agrees_with_the_core_crates_on_files() {
        let dir = std::env::temp_dir().join(format!("multiomics_wasm_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let write = |name: &str, text: &str| {
            let p = dir.join(name);
            std::fs::write(&p, text).unwrap();
            p
        };
        let (v, t, b) = (write("a.vcf", VCF_TEXT), write("a.tsv", TSV_TEXT), write("a.bed", BED_TEXT));
        let same = |ours: String, core: Value, except: &[&str]| {
            let (mut ours, mut core) = (json(&ours), core);
            for k in except {
                ours[k] = Value::Null;
                core[k] = Value::Null;
            }
            assert_eq!(ours, core);
        };
        let core = serde_json::to_value(genomics_core::analyze_vcf(&v, None).unwrap()).unwrap();
        assert_eq!(core["total_variants"], 2);
        same(analyze_genomics(VCF_TEXT.as_bytes()), core, &["tmb"]);
        let core = serde_json::to_value(transcriptomics_core::analyze_tsv(&t, None).unwrap()).unwrap();
        same(analyze_transcriptomics(TSV_TEXT.as_bytes()), core, &["sample_pca"]);
        let core = serde_json::to_value(epigenomics_core::analyze_bed(&b, None).unwrap()).unwrap();
        same(analyze_epigenomics(BED_TEXT.as_bytes()), core, &[]);
        std::fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn missing_files_are_left_out() {
        let out = json(&analyze_all(VCF_TEXT.as_bytes(), &[], BED_TEXT.as_bytes(), Some(2.0)));
        assert!(out.get("transcriptomics").is_none() && out.get("error").is_none());
        assert_eq!(out["genomics"]["tmb"]["tmb"], 1.0);
        assert_eq!(out["epigenomics"]["total_sites"], 2);
    }

    #[test]
    fn gzip_input_is_decompressed() {
        use std::io::Write;
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), Default::default());
        gz.write_all(VCF_TEXT.as_bytes()).unwrap();
        assert_eq!(analyze_genomics(&gz.finish().unwrap()), analyze_genomics(VCF_TEXT.as_bytes()));
    }

    #[test]
    fn errors_are_reported() {
        assert!(json(&analyze_all(&[], &[], &[], None))["error"].is_string());
        assert!(json(&analyze_epigenomics(b"what\never\n"))["error"].is_string());
        assert!(json(&analyze_genomics(&[0x1f, 0x8b, 1, 2]))["error"].is_string());
    }
}
