use serde::{Deserialize, Serialize};
use std::collections::HashMap;

/// Methylation of one cytosine, whatever file format it came from.
#[derive(Debug, Clone)]
pub struct MethylationRecord {
    pub chrom: String,
    pub start: u64,
    pub end: u64,
    /// Methylation percentage in [0.0, 100.0].
    pub methylation: f64,
    /// Gene name from the name column (col4) if present and non-numeric.
    pub gene: Option<String>,
}

/// Run-time settings for the epigenomics analysis.
#[derive(Debug, Clone)]
pub struct EpigenomicsOptions {
    /// Regions with mean methylation above this are hypermethylated (percent).
    pub hypermeth_threshold: f64,
    /// Regions with mean methylation below this are hypomethylated (percent).
    pub hypometh_threshold: f64,
    pub cpg_island_min_len: u64,
    pub cpg_island_min_cpoe: f64,
    /// Donor age in years; enables the age-acceleration estimate.
    pub chronological_age: Option<f64>,
    /// Records per parallel task; 0 = automatic.
    pub chunk_size: usize,
}

impl Default for EpigenomicsOptions {
    fn default() -> Self {
        Self {
            hypermeth_threshold: 80.0,
            hypometh_threshold: 20.0,
            cpg_island_min_len: 200,
            cpg_island_min_cpoe: 0.6,
            chronological_age: None,
            chunk_size: 0,
        }
    }
}

/// A detected CpG island.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CpGIsland {
    pub chrom: String,
    pub start: u64,
    pub end: u64,
    pub length: u64,
    pub mean_methylation: f64,
    /// Observed-to-expected CpG ratio (CpO/E), assuming 50 % GC because a BED
    /// file carries no sequence. ≥ 0.6 is the Gardiner-Garden & Frommer cut-off.
    pub cpoe: f64,
}

/// Per-chromosome methylation statistics.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct ChromMethylation {
    pub total_sites: u64,
    pub sum_methylation: f64,
    /// Filled at finalize time.
    pub mean_methylation: f64,
}

/// Classification of a methylation region.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq, Eq)]
pub enum RegionKind {
    /// Mean methylation above the configured threshold (default 80 %).
    Hypermethylated,
    /// Mean methylation below the configured threshold (default 20 %).
    Hypomethylated,
}

/// A genomic region with extreme methylation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MethylationRegion {
    pub chrom: String,
    pub start: u64,
    pub end: u64,
    pub mean_methylation: f64,
    pub kind: RegionKind,
}

/// Final summary produced by `EpigenomicsAccum::finalize`.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct EpigenomicsSummary {
    pub total_sites: u64,
    /// Mean methylation across all sites.
    pub global_methylation_pct: f64,
    pub per_chrom: HashMap<String, ChromMethylation>,
    pub cpg_islands: Vec<CpGIsland>,
    pub hypermethylated: Vec<MethylationRegion>,
    pub hypomethylated: Vec<MethylationRegion>,
    /// Mean methylation per gene, populated when the BED file contains gene names in col4.
    /// Empty when no gene annotations are present in the BED file.
    pub gene_methylation: HashMap<String, f64>,
    /// Horvath epigenetic age clock result (populated when BED data covers clock CpG sites).
    #[serde(default)]
    pub methylation_age: Option<crate::clock::MethylationAgeResult>,
}
