//! Normalization of single-cell counts: size factors by pooling and
//! deconvolution (Lun, Bach & Marioni 2016, Genome Biology 17:75), then log.

use anyhow::Result;
use ndarray::Array2;
use rayon::prelude::*;

use crate::io::mex::CsrMatrix;

/// Above this, the published method pre-clusters the cells first. Here the
/// library sizes are used instead.
const MAX_POOLING_CELLS: usize = 20_000;

/// Genes with a lower mean adjusted count carry too many zeros for a median.
const MIN_MEAN: f64 = 0.1;

/// Size factors proportional to total counts, with mean 1.
pub fn library_size_factors(matrix: &CsrMatrix) -> Vec<f64> {
    let mut lib = vec![0.0; matrix.n_cols];
    for (&c, &v) in matrix.indices.iter().zip(&matrix.data) {
        lib[c as usize] += v as f64;
    }
    centre(lib)
}

/// Compute per-cell size factors by pooling (scran, Lun et al. 2016).
///
/// Cells are arranged on a ring by library size. Each window of `pool_sizes`
/// neighbours is summed and compared with the average cell, which gives the sum
/// of the size factors in the window; the resulting linear system is solved by
/// least squares. Falls back to library sizes when there are fewer than twice
/// as many cells as the smallest pool, too few expressed genes, or more than
/// 20 000 cells.
///
/// The factors have mean 1; empty cells get 0.
pub fn scran_size_factors(matrix: &CsrMatrix, pool_sizes: &[usize]) -> Result<Vec<f64>> {
    let n = matrix.n_cols;
    anyhow::ensure!(n >= 2, "need at least 2 cells to compute size factors");

    let lib = library_size_factors(matrix);
    let sizes: Vec<usize> = pool_sizes.iter().copied().filter(|&p| p > 1 && 2 * p <= n).collect();
    if sizes.is_empty() || n > MAX_POOLING_CELLS || lib.contains(&0.0) {
        return Ok(lib);
    }

    // Reference: the average cell after library-size adjustment.
    let mut kept = vec![usize::MAX; matrix.n_rows];
    let mut reference = Vec::new();
    for (g, slot) in kept.iter_mut().enumerate() {
        let mean = matrix.row(g).map(|(c, v)| v as f64 / lib[c as usize]).sum::<f64>() / n as f64;
        if mean >= MIN_MEAN {
            *slot = reference.len();
            reference.push(mean);
        }
    }
    if reference.len() < 50 {
        return Ok(lib);
    }

    // Adjusted counts relative to the reference, by cell.
    let mut cells: Vec<Vec<(u32, f64)>> = vec![Vec::new(); n];
    for (g, &slot) in kept.iter().enumerate() {
        if slot != usize::MAX {
            for (c, v) in matrix.row(g) {
                let c = c as usize;
                cells[c].push((slot as u32, v as f64 / lib[c] / reference[slot]));
            }
        }
    }

    // Small libraries on one side of the ring, large on the other.
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| lib[a].total_cmp(&lib[b]).then(a.cmp(&b)));
    let ring: Vec<usize> =
        order.iter().step_by(2).chain(order.iter().skip(1).step_by(2).rev()).copied().collect();

    // Σ θ over the window = median ratio of the pooled cell to the average cell.
    let rhs: Vec<Vec<f64>> = sizes.par_iter().map(|&p| pooled_ratios(&cells, &ring, p, reference.len())).collect();
    let theta = solve_ring(&sizes, &rhs, n);

    let mut sf = vec![0.0; n];
    for (pos, &cell) in ring.iter().enumerate() {
        sf[cell] = theta[pos] * lib[cell];
    }
    // The solution can turn negative for cells with very few counts.
    if sf.iter().any(|s| !s.is_finite() || *s <= 0.0) {
        log::warn!("Pooled size factors are not all positive; using library sizes instead");
        return Ok(lib);
    }
    Ok(centre(sf))
}

fn centre(mut v: Vec<f64>) -> Vec<f64> {
    let mean = v.iter().sum::<f64>() / v.len().max(1) as f64;
    if mean > 0.0 {
        v.iter_mut().for_each(|x| *x /= mean);
    }
    v
}

fn pooled_ratios(cells: &[Vec<(u32, f64)>], ring: &[usize], size: usize, n_genes: usize) -> Vec<f64> {
    let n = ring.len();
    let mut pool = vec![0.0; n_genes];
    let add = |pool: &mut [f64], cell: usize, sign: f64| {
        for &(g, v) in &cells[cell] {
            pool[g as usize] += sign * v;
        }
    };
    for &cell in &ring[..size] {
        add(&mut pool, cell, 1.0);
    }
    let mut scratch = vec![0.0; n_genes];
    (0..n)
        .map(|start| {
            if start > 0 {
                add(&mut pool, ring[start - 1], -1.0);
                add(&mut pool, ring[(start + size - 1) % n], 1.0);
            }
            scratch.copy_from_slice(&pool);
            median(&mut scratch)
        })
        .collect()
}

fn median(v: &mut [f64]) -> f64 {
    let (mid, odd) = (v.len() / 2, v.len() % 2 == 1);
    let (below, &mut upper, _) = v.select_nth_unstable_by(mid, f64::total_cmp);
    if odd {
        upper
    } else {
        (below.iter().copied().fold(f64::NEG_INFINITY, f64::max) + upper) / 2.0
    }
}

/// Least squares for `Σ θ[o..o+p] = rhs`, by conjugate gradients (CGLS).
///
/// Weak equations θ ≈ 1 make the system full rank, as in scran.
fn solve_ring(sizes: &[usize], rhs: &[Vec<f64>], n: usize) -> Vec<f64> {
    const WEAK: f64 = 1e-3;
    let window_sums = |x: &[f64], p: usize| -> Vec<f64> {
        let mut sum: f64 = x[..p].iter().sum();
        (0..n)
            .map(|o| {
                let s = sum;
                sum += x[(o + p) % n] - x[o];
                s
            })
            .collect()
    };
    // Solve for the deviation from 1.
    let mut x = vec![0.0; n];
    let mut r: Vec<Vec<f64>> =
        sizes.iter().zip(rhs).map(|(&p, b)| b.iter().map(|v| v - p as f64).collect()).collect();
    let mut r_weak = vec![0.0; n];
    let transpose = |r: &[Vec<f64>], weak: &[f64]| -> Vec<f64> {
        let mut out: Vec<f64> = weak.iter().map(|w| w * WEAK).collect();
        for (&p, r) in sizes.iter().zip(r) {
            // Position i is covered by the windows starting at i-p+1..=i.
            for (o, s) in window_sums(r, p).into_iter().enumerate() {
                out[(o + p - 1) % n] += s;
            }
        }
        out
    };
    let mut s = transpose(&r, &r_weak);
    let mut d = s.clone();
    let mut gamma: f64 = s.iter().map(|v| v * v).sum();
    let start = gamma;
    for _ in 0..500 {
        if gamma <= start * 1e-20 || gamma == 0.0 {
            break;
        }
        let q: Vec<Vec<f64>> = sizes.iter().map(|&p| window_sums(&d, p)).collect();
        let norm: f64 = q.iter().flatten().map(|v| v * v).sum::<f64>()
            + d.iter().map(|v| (WEAK * v).powi(2)).sum::<f64>();
        let alpha = gamma / norm;
        for i in 0..n {
            x[i] += alpha * d[i];
            r_weak[i] -= alpha * WEAK * d[i];
        }
        for (r, q) in r.iter_mut().zip(&q) {
            r.iter_mut().zip(q).for_each(|(r, q)| *r -= alpha * q);
        }
        s = transpose(&r, &r_weak);
        let next: f64 = s.iter().map(|v| v * v).sum();
        let beta = next / gamma;
        gamma = next;
        d.iter_mut().zip(&s).for_each(|(d, s)| *d = s + beta * *d);
    }
    x.iter().map(|v| v + 1.0).collect()
}

/// `ln(1 + count / size_factor)` as a dense `[n_cells × n_genes]` matrix.
///
/// Size factors have mean 1, so the values stay on the scale of the counts.
pub fn log_normalize(matrix: &CsrMatrix, size_factors: &[f64]) -> Result<Array2<f32>> {
    anyhow::ensure!(
        size_factors.len() == matrix.n_cols,
        "size_factors length {} != n_cols {}",
        size_factors.len(),
        matrix.n_cols
    );
    let mut out = Array2::<f32>::zeros((matrix.n_cols, matrix.n_rows));
    for row in 0..matrix.n_rows {
        for (col, val) in matrix.row(row) {
            let j = col as usize;
            anyhow::ensure!(size_factors[j] > 0.0, "cell {} has a zero size factor", matrix.barcodes[j]);
            out[[j, row]] = (val as f64 / size_factors[j]).ln_1p() as f32;
        }
    }
    Ok(out)
}
