//! End-to-end check on simulated cells whose type and capture depth are known.

use std::fmt::Write as _;
use std::path::PathBuf;

use scrna_core::{library_size_factors, parse_10x_mex, scran_size_factors};

const TYPES: usize = 3;
const CELLS: usize = 240;
const GENES: usize = 600;

struct Rng(u64);

impl Rng {
    fn unit(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }

    fn poisson(&mut self, mean: f64) -> u32 {
        let limit = (-mean).exp();
        let (mut k, mut p) = (0, self.unit());
        while p > limit {
            k += 1;
            p *= self.unit();
        }
        k
    }
}

/// Cell `c` has type `c % TYPES`; type `t` expresses genes `t*40..t*40+40`
/// `fold[t]` times more strongly.
/// Capture depth varies eightfold and is unrelated to the type.
fn simulate(name: &str, fold: [f64; TYPES]) -> (PathBuf, Vec<f64>) {
    let mut rng = Rng(0x1234_5678_9abc_def1);
    let base: Vec<f64> = (0..GENES).map(|_| 0.3 + 3.0 * rng.unit().powi(3)).collect();
    let depth: Vec<f64> = (0..CELLS).map(|_| 0.5 * 8f64.powf(rng.unit())).collect();

    let mut entries = String::new();
    let mut nnz = 0;
    for (c, d) in depth.iter().enumerate() {
        for (g, b) in base.iter().enumerate() {
            let marker = g / 40 == c % TYPES;
            let n = rng.poisson(b * d * if marker { fold[c % TYPES] } else { 1.0 });
            if n > 0 {
                writeln!(entries, "{} {} {n}", g + 1, c + 1).unwrap();
                nnz += 1;
            }
        }
    }
    let dir = std::env::temp_dir().join(format!("multiomics_scrna_{name}_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let lines = |n: usize, f: &dyn Fn(usize) -> String| (0..n).map(f).collect::<String>();
    std::fs::write(dir.join("barcodes.tsv"), lines(CELLS, &|c| format!("CELL{c}\n"))).unwrap();
    std::fs::write(dir.join("features.tsv"), lines(GENES, &|g| format!("ID{g}\tGENE{g}\tGene Expression\n"))).unwrap();
    let header = format!("%%MatrixMarket matrix coordinate integer general\n{GENES} {CELLS} {nnz}\n");
    std::fs::write(dir.join("matrix.mtx"), header + &entries).unwrap();
    (dir, depth)
}

#[test]
fn size_factors_follow_the_capture_depth() {
    let (dir, depth) = simulate("sf", [30.0, 1.0, 1.0]);
    let m = parse_10x_mex(&dir).unwrap();
    let sf = scran_size_factors(&m, &[21, 41, 61, 81, 101]).unwrap();
    // Type 0 floods its libraries with marker counts: library sizes over-correct
    // those cells, pooled medians must not.
    let rms = |sf: &[f64]| {
        let r: Vec<f64> = sf.iter().zip(&depth).map(|(s, d)| (s / d).ln()).collect();
        let mean = r.iter().sum::<f64>() / r.len() as f64;
        (r.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / r.len() as f64).sqrt()
    };
    let (pooled, library) = (rms(&sf), rms(&library_size_factors(&m)));
    println!("rms log error: pooled {pooled:.3}, library {library:.3}");
    assert!(pooled < library / 4.0);
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn clusters_are_the_simulated_cell_types() {
    let (dir, _) = simulate("types", [6.0; 3]);
    let s = scrna_core::run_scrna_pipeline(&dir, 300, 20, 15, 1.0).unwrap();
    assert_eq!(s.n_cells_raw, CELLS);
    assert_eq!(s.n_clusters, TYPES as u32);
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn markers_and_umap_describe_the_same_types() {
    let (dir, _) = simulate("umap", [6.0; 3]);
    let s = scrna_core::run_scrna_pipeline_with(
        &dir,
        &scrna_core::ScrnaOptions { n_hvg: 300, n_pca: 20, ..Default::default() },
    )
    .unwrap();
    assert_eq!(s.clusters.len(), CELLS);
    // Every cluster holds one simulated type, and its markers belong to it.
    for cluster in 0..TYPES as u32 {
        let types: std::collections::HashSet<usize> =
            (0..CELLS).filter(|&c| s.clusters[c] == cluster).map(|c| c % TYPES).collect();
        assert_eq!(types.len(), 1);
        let t = types.into_iter().next().unwrap();
        let markers: Vec<_> = s.top_markers.iter().filter(|m| m.cluster == cluster).collect();
        assert_eq!(markers.len(), 3);
        for m in markers {
            assert_eq!(m.gene_id[4..].parse::<usize>().unwrap() / 40, t, "{}", m.gene_id);
        }
    }
    let umap = s.umap.unwrap();
    let centre = |t: usize| {
        let p: Vec<_> = umap.iter().skip(t).step_by(TYPES).collect();
        [0, 1].map(|a| p.iter().map(|q| q[a]).sum::<f32>() / p.len() as f32)
    };
    let centres: Vec<_> = (0..TYPES).map(centre).collect();
    let d = |a: [f32; 2], b: [f32; 2]| (a[0] - b[0]).hypot(a[1] - b[1]);
    let nearest_is_own = umap.iter().enumerate().filter(|(c, p)| {
        (0..TYPES).all(|t| d(**p, centres[c % TYPES]) <= d(**p, centres[t]))
    });
    assert!(nearest_is_own.count() > CELLS * 9 / 10);
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn removed_doublets_are_listed_and_not_clustered() {
    let (dir, _) = simulate("doublets", [6.0; 3]);
    let run = |remove_doublets| {
        let opts = scrna_core::ScrnaOptions {
            n_hvg: 300,
            n_pca: 20,
            umap_neighbors: None,
            remove_doublets,
            ..Default::default()
        };
        scrna_core::run_scrna_pipeline_with(&dir, &opts).unwrap()
    };
    let (kept, removed) = (run(false), run(true));
    let n = kept.doublets.as_ref().unwrap().n_doublets;
    let calls = kept.doublet_calls.as_ref().unwrap();
    assert_eq!((calls.len(), calls.iter().filter(|c| c.1).count()), (CELLS, n));
    assert!(kept.removed_doublets.is_empty());
    assert!(n <= CELLS / 50, "{n} calls among single cells");

    assert_eq!(removed.removed_doublets.len(), n);
    assert_eq!(removed.n_cells_after_qc, CELLS);
    assert_eq!((removed.barcodes.len(), removed.clusters.len()), (CELLS - n, CELLS - n));
    assert!(removed.doublet_calls.unwrap().iter().all(|c| !c.1));
    std::fs::remove_dir_all(dir).unwrap();
}
