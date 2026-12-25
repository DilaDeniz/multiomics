use serde::{Deserialize, Serialize};
use std::collections::HashMap;

use crate::cancer::{HrdScore, KataegisLocus, LohChromosome, MsiResult, TmbResult, TumorPurityResult};
use crate::cosmic::MutationalSignatureResult;
use crate::prs::PrsResult;

/// Whether a SNP is a transition or transversion, or an indel.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum TiTvClass {
    /// Purine↔purine or pyrimidine↔pyrimidine substitution.
    Transition,
    /// Purine↔pyrimidine substitution.
    Transversion,
    /// Insertion or deletion.
    Indel,
    /// MNV, symbolic allele, breakend or ambiguous.
    #[default]
    Other,
}

/// Predicted functional impact (SnpEff / VEP), ordered by severity.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub enum Impact {
    Modifier,
    Low,
    Moderate,
    High,
}

impl Impact {
    pub fn from_bytes(b: &[u8]) -> Option<Self> {
        match b {
            b"HIGH" => Some(Impact::High),
            b"MODERATE" => Some(Impact::Moderate),
            b"LOW" => Some(Impact::Low),
            b"MODIFIER" => Some(Impact::Modifier),
            _ => None,
        }
    }
}

/// A single parsed variant record, cheaply cloneable.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct VariantRecord {
    pub chrom: String,
    pub pos: u64,
    pub ref_allele: String,
    pub alt_allele: String,
    /// Phred-scaled quality score from QUAL column.
    pub qual: f32,
    pub titv: TiTvClass,
    /// Allele fraction in the analysed sample (FORMAT AF/VAF/AD), or INFO/AF.
    pub af: Option<f32>,
    /// Gene name from INFO/GENE, ANN or CSQ, if present.
    pub gene: Option<String>,
    /// dbSNP identifier from the ID column.
    #[serde(default)]
    pub rsid: Option<String>,
    /// FILTER was exactly `PASS`.
    #[serde(default)]
    pub pass: bool,
    /// Most severe predicted impact, when the VCF is annotated.
    #[serde(default)]
    pub impact: Option<Impact>,
    /// Called allele indices in the analysed sample (0 = REF).
    #[serde(default)]
    pub gt: Option<[Option<u8>; 2]>,
}

impl VariantRecord {
    /// The change made by the first sequence ALT allele.
    #[inline]
    pub fn change(&self) -> crate::alleles::AlleleChange<'_> {
        match crate::alleles::primary_alt(self.alt_allele.as_bytes()) {
            Some((_, alt)) => crate::alleles::classify(self.ref_allele.as_bytes(), alt),
            None => crate::alleles::AlleleChange::Other,
        }
    }

    /// High-confidence call whose annotation, if any, is protein-altering.
    ///
    /// Callers such as Mutect2 leave QUAL empty; there FILTER=PASS decides.
    #[inline]
    pub fn is_high_impact(&self, min_qual: f32) -> bool {
        let confident = self.qual > min_qual || (self.qual == 0.0 && self.pass);
        confident && self.impact.is_none_or(|i| i >= Impact::Moderate)
    }
}

/// Run-time settings for the genomics analysis.
#[derive(Debug, Clone)]
pub struct GenomicsOptions {
    pub vcf: crate::vcf::VcfOptions,
    /// Leave out variants outside these regions.
    pub regions: Option<std::sync::Arc<crate::regions::Regions>>,
    /// QUAL above which a variant counts as high-confidence.
    pub high_impact_qual: f64,
    /// Allele fractions below this are left out of the histogram.
    pub min_af: f64,
    /// Upper bound on retained high-impact records (highest QUAL first).
    pub max_high_impact: usize,
    /// Records per parallel task; 0 = automatic.
    pub chunk_size: usize,
}

impl Default for GenomicsOptions {
    fn default() -> Self {
        Self {
            vcf: Default::default(),
            regions: None,
            high_impact_qual: 30.0,
            min_af: 0.0,
            max_high_impact: 10_000,
            chunk_size: 0,
        }
    }
}

/// Per-chromosome variant counts.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct ChromDensity {
    pub total: u64,
    pub snps: u64,
    pub indels: u64,
}

/// Final summary produced by `GenomicsAccum::finalize`.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct GenomicsSummary {
    pub total_variants: u64,
    pub snp_count: u64,
    pub indel_count: u64,
    /// Ratio of transitions to transversions (expected ~2.0–2.1 for WGS).
    pub titv_ratio: f64,
    pub per_chrom: HashMap<String, ChromDensity>,
    /// High-confidence variants (QUAL above threshold, or PASS when the caller
    /// emits no QUAL) that are not annotated as LOW/MODIFIER impact.
    pub high_impact: Vec<VariantRecord>,
    /// Allele frequency histogram: 20 bins over [0.0, 1.0).
    pub af_histogram: Vec<u64>,
    /// Approximate count of unique (chrom, pos) positions.
    pub unique_positions: u64,
    /// All gene names appearing in high-impact variants.
    pub high_impact_genes: Vec<String>,
    /// Tumor purity estimate (None until set by integration layer).
    #[serde(default)]
    pub tumor_purity: Option<TumorPurityResult>,
    /// Kataegis (hypermutation) loci detected from all variants.
    #[serde(default)]
    pub kataegis_loci: Vec<KataegisLocus>,
    /// Homologous recombination deficiency score from indel spectrum.
    #[serde(default)]
    pub hrd: Option<HrdScore>,
    /// Per-chromosome loss of heterozygosity assessment.
    #[serde(default)]
    pub loh_chromosomes: Vec<LohChromosome>,
    /// Tumor mutational burden (filled in by runner after context detection).
    #[serde(default)]
    pub tmb: Option<TmbResult>,
    /// Microsatellite instability score derived from homopolymer indel fraction.
    #[serde(default)]
    pub msi: Option<MsiResult>,
    /// COSMIC mutational signature analysis.
    #[serde(default)]
    pub cosmic_signatures: Option<MutationalSignatureResult>,
    /// Polygenic scores from user-supplied PGS Catalog scoring files.
    #[serde(default)]
    pub prs_scores: Vec<PrsResult>,
    /// Complete variant list, retained in memory for reference-guided analyses
    /// (e.g. 96-channel COSMIC deconvolution) that run after the parse phase.
    /// Never serialized — it would bloat the JSON report with the full VCF.
    #[serde(skip)]
    pub all_variants: Vec<VariantRecord>,
    /// Number of high-impact variants before `high_impact` was capped.
    #[serde(default)]
    pub n_high_impact: u64,
    /// Variants per annotated gene, whatever their impact. Empty when the VCF
    /// has no gene annotation.
    #[serde(default)]
    pub gene_variant_counts: HashMap<String, u64>,
    /// Records excluded because FILTER named a failed filter.
    #[serde(default)]
    pub n_filtered: u64,
    /// gVCF reference blocks and homozygous-reference genotypes skipped.
    #[serde(default)]
    pub n_non_variant: u64,
    /// Sample column that was analysed.
    #[serde(default)]
    pub sample: Option<String>,
    /// Variants left out because they lie outside the target regions.
    #[serde(default)]
    pub n_off_target: u64,
    /// Size of the target regions, when they were given.
    #[serde(default)]
    pub target_bp: Option<u64>,
    /// Zygosity and sex chromosomes; absent without genotypes.
    #[serde(default)]
    pub sample_qc: Option<crate::sample_qc::SampleQc>,
}
