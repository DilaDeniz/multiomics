//! KNN graph construction: exact for up to 20 000 cells, random-projection
//! approximate nearest neighbours above that.

use ndarray::Array2;
use rayon::prelude::*;

/// Largest data set searched exhaustively.
const MAX_EXACT_CELLS: usize = 20_000;

/// Sparse KNN graph over cells.
pub struct KnnGraph {
    /// Number of cells.
    pub n_cells: usize,
    /// Number of neighbours per cell.
    pub k: usize,
    /// `n_cells × k` neighbour lists (cell indices).
    pub neighbors: Vec<Vec<u32>>,
}

/// Build a KNN graph from a cell embedding by Euclidean distance.
///
/// Above 20 000 cells, uses random-projection LSH (20 projections, ±15 position window) to
/// identify candidates, then ranks by exact Euclidean distance.
///
/// `embedding`: `[n_cells, n_components]`.
pub fn build_knn_graph(embedding: &Array2<f32>, k: usize) -> KnnGraph {
    let (n_cells, n_components) = embedding.dim();
    if n_cells == 0 || n_components == 0 {
        return KnnGraph {
            n_cells,
            k,
            neighbors: vec![Vec::new(); n_cells],
        };
    }

    let k_actual = k.min(n_cells - 1);
    let embedding = embedding.as_standard_layout();
    let row = |i: usize| &embedding.as_slice().unwrap()[i * n_components..(i + 1) * n_components];
    let nearest = |i: usize, candidates: &mut dyn Iterator<Item = usize>| -> Vec<u32> {
        let mut dists: Vec<(f32, u32)> =
            candidates.filter(|&c| c != i).map(|c| (squared_distance(row(i), row(c)), c as u32)).collect();
        let closer = |a: &(f32, u32), b: &(f32, u32)| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1));
        if k_actual < dists.len() {
            dists.select_nth_unstable_by(k_actual, closer);
            dists.truncate(k_actual);
        }
        dists.sort_unstable_by(closer);
        dists.into_iter().map(|d| d.1).collect()
    };
    if n_cells <= MAX_EXACT_CELLS {
        let neighbors = (0..n_cells).into_par_iter().map(|i| nearest(i, &mut (0..n_cells))).collect();
        return KnnGraph { n_cells, k: k_actual, neighbors };
    }

    const N_PROJ: usize = 20;
    let window = 15.max(k_actual);

    // Generate random unit projection vectors via xorshift + Box-Muller
    let projections = random_projections(n_components, N_PROJ);

    // Project each cell onto each projection vector: proj_values[p][i]
    let proj_values: Vec<Vec<f32>> = projections
        .iter()
        .map(|proj| {
            (0..n_cells)
                .map(|i| {
                    let row = embedding.row(i);
                    row.iter().zip(proj.iter()).map(|(a, b)| a * b).sum()
                })
                .collect()
        })
        .collect();

    // For each projection, sort cells by projection value and record sorted order
    let sorted_orders: Vec<Vec<usize>> = proj_values
        .iter()
        .map(|pv| {
            let mut order: Vec<usize> = (0..n_cells).collect();
            order.sort_by(|&a, &b| {
                pv[a]
                    .partial_cmp(&pv[b])
                    .unwrap_or(std::cmp::Ordering::Equal)
            });
            order
        })
        .collect();

    // For each cell, invert to find its position in each sorted order
    let mut pos_in_order: Vec<Vec<usize>> = vec![vec![0usize; N_PROJ]; n_cells];
    for (p, order) in sorted_orders.iter().enumerate() {
        for (rank, &cell) in order.iter().enumerate() {
            pos_in_order[cell][p] = rank;
        }
    }

    let neighbors = pos_in_order
        .par_iter()
        .enumerate()
        .map(|(i, cell_positions)| {
            let mut candidates: Vec<usize> = cell_positions
                .iter()
                .zip(&sorted_orders)
                .flat_map(|(&rank, order)| {
                    &order[rank.saturating_sub(window)..(rank + window + 1).min(n_cells)]
                })
                .copied()
                .collect();
            candidates.sort_unstable();
            candidates.dedup();
            nearest(i, &mut candidates.into_iter())
        })
        .collect();

    KnnGraph { n_cells, k: k_actual, neighbors }
}

fn squared_distance(a: &[f32], b: &[f32]) -> f32 {
    a.iter().zip(b).map(|(x, y)| (x - y) * (x - y)).sum()
}

/// Generate `n_proj` random unit vectors of dimension `dim` using
/// xorshift64 + Box-Muller transform.
fn random_projections(dim: usize, n_proj: usize) -> Vec<Vec<f32>> {
    let mut seed: u64 = 0x9e37_79b9_7f4a_7c15;
    let mut rng = move || -> f64 {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        (seed >> 11) as f64 / (1u64 << 53) as f64
    };

    let mut out = Vec::with_capacity(n_proj);
    for _ in 0..n_proj {
        let mut v: Vec<f32> = Vec::with_capacity(dim);
        let mut i = 0;
        while i < dim {
            // Box-Muller transform
            let u1 = rng().max(1e-300);
            let u2 = rng();
            let r = (-2.0 * u1.ln()).sqrt();
            let theta = std::f64::consts::TAU * u2;
            v.push((r * theta.cos()) as f32);
            if i + 1 < dim {
                v.push((r * theta.sin()) as f32);
            }
            i += 2;
        }
        // Normalise
        let norm: f32 = v.iter().map(|x| x * x).sum::<f32>().sqrt();
        if norm > 1e-12 {
            for x in &mut v {
                *x /= norm;
            }
        }
        out.push(v);
    }
    out
}
