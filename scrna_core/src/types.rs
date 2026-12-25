//! Shared summary types for the single-cell pipeline.

use crate::de::ClusterMarker;

/// Outcome of the doublet detection.
#[derive(Debug, Clone, serde::Serialize)]
pub struct DoubletSummary {
    pub n_doublets: usize,
    /// Whether the called cells were left out of the clustering.
    pub removed: bool,
    pub expected_rate: f64,
    /// Absent when the simulated doublets do not separate from the cells; no
    /// cell is called then.
    pub threshold: Option<f32>,
    /// Fraction of simulated doublets that can be recognised.
    pub detectable_fraction: f64,
}

/// High-level summary produced by [`crate::run_scrna_pipeline`].
#[derive(Debug, Clone, serde::Serialize)]
pub struct SingleCellSummary {
    /// Number of cells before QC filtering.
    pub n_cells_raw: usize,
    /// Number of cells retained after QC filtering.
    pub n_cells_after_qc: usize,
    /// Total number of features (genes) in the dataset.
    pub n_genes: usize,
    /// Number of highly variable genes selected.
    pub n_hvg: usize,
    /// Number of Leiden clusters identified.
    pub n_clusters: u32,
    /// Median number of detected genes per cell (post-QC).
    pub median_genes_per_cell: f64,
    /// Median total UMI counts per cell (post-QC).
    pub median_counts_per_cell: f64,
    /// Cells per cluster, largest first.
    pub cluster_sizes: Vec<usize>,
    /// Up to three up-regulated marker genes per cluster.
    pub top_markers: Vec<ClusterMarker>,
    /// Absent below 100 cells or when switched off.
    pub doublets: Option<DoubletSummary>,
    /// Barcode and cluster of every analysed cell, in file order.
    #[serde(skip)]
    pub barcodes: Vec<String>,
    /// Doublet score and call of the same cells.
    #[serde(skip)]
    pub doublet_calls: Option<Vec<(f32, bool)>>,
    /// Barcode and score of the doublets that were removed.
    #[serde(skip)]
    pub removed_doublets: Vec<(String, f32)>,
    #[serde(skip)]
    pub clusters: Vec<u32>,
    /// Two-dimensional UMAP coordinates of the same cells.
    #[serde(skip)]
    pub umap: Option<Vec<[f32; 2]>>,
}

/// Settings for [`crate::run_scrna_pipeline_with`].
#[derive(Debug, Clone)]
pub struct ScrnaOptions {
    pub n_hvg: usize,
    pub n_pca: usize,
    pub n_neighbors: usize,
    pub leiden_resolution: f64,
    /// Neighbours for the UMAP embedding; `None` skips it.
    pub umap_neighbors: Option<usize>,
    /// Use the GPU for UMAP when the `gpu` feature is compiled in.
    pub use_gpu: bool,
    /// Doublet detection; `None` skips it.
    pub doublets: Option<crate::doublets::DoubletOptions>,
    /// Leave the called doublets out of the clustering.
    pub remove_doublets: bool,
}

impl Default for ScrnaOptions {
    fn default() -> Self {
        Self {
            n_hvg: 2000,
            n_pca: 50,
            n_neighbors: 15,
            leiden_resolution: 1.0,
            umap_neighbors: Some(15),
            use_gpu: true,
            doublets: Some(Default::default()),
            remove_doublets: false,
        }
    }
}
