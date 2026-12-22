pub mod accum;
pub mod narrowpeak;
pub mod peaks;
pub mod types;

pub use accum::AtacAccum;
pub use narrowpeak::parse_narrowpeak;
pub use peaks::{call_peaks, summarize_peaks, CalledPeak, PeakSummary};
pub use types::{AtacOptions, AtacPeak, AtacSummary, ChromPeakStats};

use anyhow::Result;
use biomics_core::{parallel_fold_with, ProgressEvent};
use crossbeam_channel::Sender;
use std::path::Path;

/// Parse a narrowPeak file and compute open-chromatin statistics in parallel.
///
/// Malformed lines are logged and skipped, not propagated as errors.
pub fn analyze_narrowpeak(
    path: &Path,
    progress_tx: Option<&Sender<ProgressEvent>>,
) -> Result<AtacSummary> {
    analyze_narrowpeak_with(path, &AtacOptions::default(), progress_tx)
}

/// [`analyze_narrowpeak`] with explicit thresholds.
pub fn analyze_narrowpeak_with(
    path: &Path,
    opts: &AtacOptions,
    progress_tx: Option<&Sender<ProgressEvent>>,
) -> Result<AtacSummary> {
    let records = parse_narrowpeak(path)?;
    parallel_fold_with(&records, "atac", progress_tx, opts.chunk_size, || {
        AtacAccum::with_options(opts)
    })
}
