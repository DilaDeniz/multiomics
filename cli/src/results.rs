//! Everything one run produced. `None` means that the module did not run.

use epigenomics_core::EpigenomicsSummary;
use genomics_core::{CnvSummary, FastqSummary, GenomicsSummary, SomaticCall, SomaticSummary};
use integration_layer::IntegrationSummary;
use proteomics_core::ProteomicsSummary;
use scrna_core::SingleCellSummary;
use serde::Serialize;
use transcriptomics_core::{QuantSummary, TranscriptomicsSummary};

use crate::compare::ComparisonSummary;

#[derive(Debug, Serialize)]
pub struct SomaticReport {
    #[serde(flatten)]
    pub summary: SomaticSummary,
    /// Calls that pass all filters; written to `somatic.vcf`.
    #[serde(skip)]
    pub calls: Vec<SomaticCall>,
}

#[derive(Default)]
pub struct Results {
    pub genomics: Option<GenomicsSummary>,
    pub transcriptomics: Option<TranscriptomicsSummary>,
    pub epigenomics: Option<EpigenomicsSummary>,
    pub integration: IntegrationSummary,
    #[cfg(feature = "atac")]
    pub atac: Option<atacseq_core::AtacSummary>,
    pub cnv: Option<CnvSummary>,
    pub somatic: Option<SomaticReport>,
    pub quant: Option<QuantSummary>,
    pub fastq: Option<FastqSummary>,
    pub scrna: Option<SingleCellSummary>,
    pub proteomics: Option<ProteomicsSummary>,
    pub comparison: Option<ComparisonSummary>,
    /// Requested analyses that could not be completed.
    pub failures: Vec<String>,
    pub threads: usize,
    pub elapsed_secs: f64,
}
