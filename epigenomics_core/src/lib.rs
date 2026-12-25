pub mod accum;
pub mod bed;
pub mod clock;
pub mod cpg;
pub mod dmr;
mod horvath_table;
#[cfg(feature = "longread")]
pub mod longread;
pub mod types;

pub use accum::EpigenomicsAccum;
pub use bed::parse_bed;
pub use clock::{compute_methylation_age, MethylationAgeResult};
pub use cpg::detect_cpg_islands;
pub use dmr::{find_dmrs, Dmr, DmrOptions, DmrSummary, SiteMethylation};
#[cfg(feature = "longread")]
pub use longread::{longread_to_methylation_records, parse_longread_methylation, LongReadMethCall};
pub use types::{
    ChromMethylation, CpGIsland, EpigenomicsOptions, EpigenomicsSummary, MethylationRecord, MethylationRegion,
    RegionKind,
};

use anyhow::Result;
use crossbeam_channel::Sender;
use std::path::Path;

use biomics_core::{parallel_fold_with, ProgressEvent};

/// Run the full epigenomics analysis pipeline on a methylation file.
pub fn analyze_bed(
    path: &Path,
    progress_tx: Option<&Sender<ProgressEvent>>,
) -> Result<EpigenomicsSummary> {
    analyze_bed_with(path, &EpigenomicsOptions::default(), progress_tx)
}

/// [`analyze_bed`] with explicit thresholds.
pub fn analyze_bed_with(
    path: &Path,
    opts: &EpigenomicsOptions,
    progress_tx: Option<&Sender<ProgressEvent>>,
) -> Result<EpigenomicsSummary> {
    analyze_records(&parse_bed(path)?, opts, progress_tx)
}

/// [`analyze_bed_with`] for records that are already in memory.
pub fn analyze_records(
    records: &[MethylationRecord],
    opts: &EpigenomicsOptions,
    progress_tx: Option<&Sender<ProgressEvent>>,
) -> Result<EpigenomicsSummary> {
    parallel_fold_with(records, "epigenomics", progress_tx, opts.chunk_size, || {
        EpigenomicsAccum::with_options(opts)
    })
}
