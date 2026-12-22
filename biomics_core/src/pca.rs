//! Principal component analysis without external linear-algebra dependencies.
//!
//! Works on the smaller of the two cross-product matrices, so both "few
//! samples, many genes" and "many genes, few features" are cheap.

/// Principal component scores of `n` observations.
#[derive(Debug, Clone, Default)]
pub struct Pca {
    /// `scores[observation][component]`.
    pub scores: Vec<Vec<f64>>,
    /// Fraction of the *total* variance carried by each component.
    pub explained_variance_ratio: Vec<f64>,
}

/// PCA of a row-major `n × d` matrix, centred per column.
///
/// At most `k` components are returned, and never more than `min(n − 1, d)`.
/// The sign of each component is fixed so that its largest absolute score is
/// positive. A matrix without variance gives no components.
pub fn pca(data: &[f64], n: usize, d: usize, k: usize) -> Pca {
    assert_eq!(data.len(), n * d, "matrix shape does not match its data");
    let k = k.min(n.saturating_sub(1)).min(d);
    let empty = Pca { scores: vec![Vec::new(); n], explained_variance_ratio: Vec::new() };
    if k == 0 {
        return empty;
    }

    let mut x = data.to_vec();
    for j in 0..d {
        let mean = (0..n).map(|i| x[i * d + j]).sum::<f64>() / n as f64;
        (0..n).for_each(|i| x[i * d + j] -= mean);
    }

    // Eigenvectors of X·Xᵀ are the scaled scores; those of Xᵀ·X the loadings.
    let gram = n <= d;
    let m = n.min(d);
    let mut c = vec![0.0; m * m];
    if gram {
        for i in 0..n {
            for j in i..n {
                let (a, b) = (&x[i * d..(i + 1) * d], &x[j * d..(j + 1) * d]);
                let v = a.iter().zip(b).map(|(p, q)| p * q).sum();
                c[i * m + j] = v;
                c[j * m + i] = v;
            }
        }
    } else {
        for row in x.chunks_exact(d) {
            for i in 0..d {
                for j in i..d {
                    c[i * m + j] += row[i] * row[j];
                }
            }
        }
        for i in 0..d {
            for j in 0..i {
                c[i * m + j] = c[j * m + i];
            }
        }
    }

    let total: f64 = (0..m).map(|i| c[i * m + i]).sum();
    if total <= f64::EPSILON * m as f64 {
        return empty;
    }
    let eigen = top_eigen(&c, m, k);

    let mut out = empty;
    for (value, vector) in eigen {
        let value = value.max(0.0);
        let mut scores: Vec<f64> = if gram {
            vector.iter().map(|u| u * value.sqrt()).collect()
        } else {
            x.chunks_exact(d).map(|r| r.iter().zip(&vector).map(|(a, b)| a * b).sum()).collect()
        };
        let peak = scores.iter().copied().fold(0.0, |a: f64, b| if b.abs() > a.abs() { b } else { a });
        if peak < 0.0 {
            scores.iter_mut().for_each(|s| *s = -*s);
        }
        out.explained_variance_ratio.push(value / total);
        for (row, s) in out.scores.iter_mut().zip(scores) {
            row.push(s);
        }
    }
    out
}

/// Largest `k` eigenpairs of a symmetric positive semi-definite `n × n` matrix.
fn top_eigen(a: &[f64], n: usize, k: usize) -> Vec<(f64, Vec<f64>)> {
    if n <= 64 {
        let mut pairs = jacobi(a.to_vec(), n);
        pairs.truncate(k);
        return pairs;
    }
    // Subspace iteration with a Rayleigh–Ritz step; oversampling makes the
    // leading `k` directions converge quickly.
    let p = (k + 8).min(n);
    let mut state = 0x9E37_79B9_7F4A_7C15u64;
    let mut q: Vec<Vec<f64>> = (0..p)
        .map(|_| {
            (0..n)
                .map(|_| {
                    state ^= state << 13;
                    state ^= state >> 7;
                    state ^= state << 17;
                    (state >> 11) as f64 / (1u64 << 53) as f64 - 0.5
                })
                .collect()
        })
        .collect();
    let mul = |v: &[f64]| -> Vec<f64> {
        a.chunks_exact(n).map(|r| r.iter().zip(v).map(|(x, y)| x * y).sum()).collect()
    };
    let mut previous = vec![0.0; k];
    let mut best = Vec::new();
    for _ in 0..500 {
        orthonormalise(&mut q);
        let aq: Vec<Vec<f64>> = q.iter().map(|v| mul(v)).collect();
        let p = q.len();
        let mut small = vec![0.0; p * p];
        for i in 0..p {
            for j in 0..p {
                small[i * p + j] = q[i].iter().zip(&aq[j]).map(|(x, y)| x * y).sum();
            }
        }
        let ritz = jacobi(small, p);
        let rotate = |basis: &[Vec<f64>], w: &[f64]| -> Vec<f64> {
            let mut v = vec![0.0; n];
            for (b, c) in basis.iter().zip(w) {
                v.iter_mut().zip(b).for_each(|(x, y)| *x += c * y);
            }
            v
        };
        best = ritz.iter().take(k).map(|(l, w)| (*l, rotate(&q, w))).collect();
        let converged = best
            .iter()
            .zip(&previous)
            .all(|((l, _), old): (&(f64, Vec<f64>), _)| (l - old).abs() <= 1e-12 * best[0].0.abs());
        previous = best.iter().map(|(l, _)| *l).collect();
        q = ritz.iter().map(|(_, w)| rotate(&aq, w)).collect();
        if converged {
            break;
        }
    }
    best
}

/// Modified Gram–Schmidt; directions that vanish are dropped.
fn orthonormalise(q: &mut Vec<Vec<f64>>) {
    let mut done: Vec<Vec<f64>> = Vec::with_capacity(q.len());
    for mut v in q.drain(..) {
        let before = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        for _ in 0..2 {
            for u in &done {
                let dot: f64 = u.iter().zip(&v).map(|(a, b)| a * b).sum();
                v.iter_mut().zip(u).for_each(|(x, y)| *x -= dot * y);
            }
        }
        let norm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        if norm > 1e-10 * before && norm > 0.0 {
            v.iter_mut().for_each(|x| *x /= norm);
            done.push(v);
        }
    }
    *q = done;
}

/// All eigenpairs of a symmetric matrix by cyclic Jacobi rotations, largest first.
fn jacobi(mut a: Vec<f64>, n: usize) -> Vec<(f64, Vec<f64>)> {
    let mut v = vec![0.0; n * n];
    (0..n).for_each(|i| v[i * n + i] = 1.0);
    let scale: f64 = a.iter().map(|x| x * x).sum();
    for _ in 0..100 {
        let off: f64 = (0..n)
            .flat_map(|i| (0..i).map(move |j| (i, j)))
            .map(|(i, j)| a[i * n + j] * a[i * n + j])
            .sum();
        if off <= 1e-28 * scale {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                let apq = a[p * n + q];
                if apq == 0.0 {
                    continue;
                }
                let theta = (a[q * n + q] - a[p * n + p]) / (2.0 * apq);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for r in 0..n {
                    let (x, y) = (a[r * n + p], a[r * n + q]);
                    a[r * n + p] = c * x - s * y;
                    a[r * n + q] = s * x + c * y;
                }
                for r in 0..n {
                    let (x, y) = (a[p * n + r], a[q * n + r]);
                    a[p * n + r] = c * x - s * y;
                    a[q * n + r] = s * x + c * y;
                }
                for r in 0..n {
                    let (x, y) = (v[r * n + p], v[r * n + q]);
                    v[r * n + p] = c * x - s * y;
                    v[r * n + q] = s * x + c * y;
                }
            }
        }
    }
    let mut out: Vec<(f64, Vec<f64>)> = (0..n)
        .map(|j| (a[j * n + j], (0..n).map(|i| v[i * n + j]).collect()))
        .collect();
    out.sort_by(|x, y| y.0.total_cmp(&x.0));
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matches_a_hand_computed_case() {
        // Two uncorrelated axes with variances 4:1 → 80 % and 20 %.
        let x = [2.0, 1.0, 2.0, -1.0, -2.0, 1.0, -2.0, -1.0];
        let r = pca(&x, 4, 2, 2);
        assert!((r.explained_variance_ratio[0] - 0.8).abs() < 1e-12);
        assert!((r.explained_variance_ratio[1] - 0.2).abs() < 1e-12);
        assert!((r.scores[0][0].abs() - 2.0).abs() < 1e-12);
        assert!((r.scores[0][1].abs() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn both_orientations_and_solvers_agree() {
        // Rank-2 structure plus noise, larger than the Jacobi cut-off.
        let (n, d) = (90, 80);
        let mut x = vec![0.0; n * d];
        for i in 0..n {
            for j in 0..d {
                let (a, b) = ((i as f64 * 0.7).sin(), (i as f64 * 0.31).cos());
                x[i * d + j] = 9.0 * a * (j as f64 * 0.2).cos()
                    + 4.0 * b * (j as f64 * 0.5).sin()
                    + ((i * 31 + j * 17) % 13) as f64 / 13.0;
            }
        }
        let wide = pca(&x, n, d, 2); // covariance, subspace iteration
        // Zero columns change nothing but force the Gram matrix.
        let d2 = 100;
        let mut y = vec![0.0; n * d2];
        for i in 0..n {
            y[i * d2..i * d2 + d].copy_from_slice(&x[i * d..(i + 1) * d]);
        }
        let gram = pca(&y, n, d2, 2);
        for c in 0..2 {
            let (a, b) = (wide.explained_variance_ratio[c], gram.explained_variance_ratio[c]);
            assert!((a - b).abs() < 1e-9, "{a} {b}");
            for i in 0..n {
                assert!((wide.scores[i][c] - gram.scores[i][c]).abs() < 1e-4);
            }
        }
        assert!(wide.explained_variance_ratio.iter().sum::<f64>() < 1.0);
    }

    #[test]
    fn degenerate_input_has_no_components() {
        assert!(pca(&[3.0; 6], 3, 2, 2).explained_variance_ratio.is_empty());
        assert!(pca(&[1.0, 2.0], 1, 2, 2).explained_variance_ratio.is_empty());
        assert!(pca(&[], 0, 0, 2).scores.is_empty());
    }
}
