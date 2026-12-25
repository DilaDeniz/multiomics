pub mod accum;
pub mod alleles;
pub mod cancer;
pub mod cnv;
pub mod cosmic;
pub mod cosmic_ref;
pub mod prs;
pub mod reference;
pub mod regions;
pub mod sample_qc;
pub mod cnv_coverage;
pub mod fastq;
pub mod types;
pub mod vcf;

pub use accum::GenomicsAccum;
pub use cancer::{
    compute_hrd_score, compute_hrd_score_with_reference, compute_msi_with_reference, detect_kataegis, detect_loh,
    estimate_tumor_purity, HrdScore, KataegisLocus, LohChromosome, TumorPurityResult,
};
pub use cnv::{genome_size_from_header, parse_cnv_vcf, summarize_cnv, CnvRecord, CnvSummary};
pub use cnv_coverage::{
    compute_depth_bins, segment_bins, summarize_coverage_cnv, CnvSegment, CoverageCnvSummary,
    DepthBin,
};
pub use fastq::{parse_fastq, FastqSummary};
pub use prs::{score_vcf, PrsResult, ScoringFile};
pub use reference::load_reference;
pub use regions::Regions;
pub use sample_qc::{genotype_concordance, DonorMatch, GenotypeConcordance, SampleQc, SexChromosomes};
pub use types::{ChromDensity, GenomicsOptions, GenomicsSummary, Impact, TiTvClass, VariantRecord};
pub use vcf::{parse_vcf, parse_vcf_with, ParsedVcf, VcfOptions};

pub mod assembly;
pub mod genotyper;
pub mod pairhmm;
pub mod pileup;
pub use assembly::{assemble_haplotypes, find_active_regions, ActiveRead, ActiveRegion};
pub use genotyper::{
    call_variants, call_variants_assembled, call_variants_from_bam, Genotype, GenotypeCall,
};
pub use pairhmm::{log_sum_exp, pair_hmm_log_prob};
pub use pileup::{build_pileup, PileupBase, PileupColumn};

pub mod aligner;
pub use aligner::{Alignment, ReferenceIndex};

pub mod somatic;
pub use somatic::{
    call_somatic_from_bams, call_somatic_variants, summarize_somatic, SomaticCall, SomaticSummary,
};

pub mod splice_aligner;
pub use splice_aligner::{SpliceAlignment, SpliceIndex, SpliceJunction};

use anyhow::Result;
use crossbeam_channel::Sender;
use std::path::Path;

use biomics_core::{parallel_fold_with, ProgressEvent};

/// Run the full genomics analysis pipeline on a VCF file.
pub fn analyze_vcf(
    path: &Path,
    progress_tx: Option<&Sender<ProgressEvent>>,
) -> Result<GenomicsSummary> {
    analyze_vcf_with(path, &GenomicsOptions::default(), progress_tx)
}

/// [`analyze_vcf`] with explicit thresholds and VCF reading options.
pub fn analyze_vcf_with(
    path: &Path,
    opts: &GenomicsOptions,
    progress_tx: Option<&Sender<ProgressEvent>>,
) -> Result<GenomicsSummary> {
    let mut parsed = parse_vcf_with(path, &opts.vcf)?;
    let n_parsed = parsed.records.len();
    if let Some(regions) = &opts.regions {
        parsed.records.retain(|v| regions.overlaps(&v.chrom, v.pos, v.ref_allele.len()));
    }
    let mut summary = parallel_fold_with(
        &parsed.records,
        "genomics",
        progress_tx,
        opts.chunk_size,
        || GenomicsAccum::with_options(opts),
    )?;
    summary.n_filtered = parsed.n_filtered;
    summary.n_non_variant = parsed.n_non_variant;
    summary.sample = parsed.sample;
    summary.n_off_target = (n_parsed - parsed.records.len()) as u64;
    summary.target_bp = opts.regions.as_ref().map(|r| r.total_bp());
    Ok(summary)
}
