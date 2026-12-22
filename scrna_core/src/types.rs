//! Shared summary types for the single-cell pipeline.

use crate::de::ClusterMarker;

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
    /// Barcode and cluster of every cell that passed QC, in file order.
    #[serde(skip)]
    pub barcodes: Vec<String>,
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
        }
    }
}
