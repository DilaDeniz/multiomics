pub mod accum;
pub mod deseq2;
pub mod diffexpr;
pub mod quantify;
pub mod tsv;
pub mod types;

pub use accum::TranscriptomicsAccum;
pub use deseq2::{deseq2_differential_expression, normalize_counts, NormalizedMatrix, SizeFactors};
pub use diffexpr::{
    differential_expression, significant_de, significant_de_genes, DeThresholds,
};
pub use quantify::{
    count_reads, parse_gtf, quantify, summarize_quant, GeneCounts, GeneInterval, QuantSummary,
    Strandedness,
};
pub use tsv::parse_tsv;
pub use types::{DiffExprResult, GeneRecord, GeneStats, SamplePca, TranscriptomicsOptions, TranscriptomicsSummary};

use anyhow::{bail, Result};
use crossbeam_channel::Sender;
use std::path::Path;

use biomics_core::{parallel_fold_with, ProgressEvent};

/// Run the full transcriptomics analysis pipeline on an expression matrix TSV.
pub fn analyze_tsv(
    path: &Path,
    progress_tx: Option<&Sender<ProgressEvent>>,
) -> Result<TranscriptomicsSummary> {
    analyze_tsv_with(path, &TranscriptomicsOptions::default(), progress_tx)
}

/// [`analyze_tsv`] with explicit settings.
///
/// Differential expression is computed for any n ≥ 2 samples:
/// - TPM input: Welch t-test on log₂ values
/// - raw counts: negative-binomial GLM with DESeq2-style shrinkage
/// - one sample per group: log₂ fold change only
pub fn analyze_tsv_with(
    path: &Path,
    opts: &TranscriptomicsOptions,
    progress_tx: Option<&Sender<ProgressEvent>>,
) -> Result<TranscriptomicsSummary> {
    let (records, sample_names) = parse_tsv(path)?;
    let n = sample_names.len();

    // Fold thresholds such as "expressed" need library-size-corrected values.
    let cpm;
    let normalised = if opts.raw_counts {
        cpm = counts_per_million(&records, n);
        &cpm
    } else {
        &records
    };

    let mut summary = parallel_fold_with(
        normalised,
        "transcriptomics",
        progress_tx,
        opts.chunk_size,
        || TranscriptomicsAccum::with_options(opts),
    )?;

    if let Some([g1, g2]) = resolve_groups(&sample_names, opts.groups.as_ref())? {
        let replicated = g1.len() >= 2 && g2.len() >= 2;
        let (mut de, method) = if opts.raw_counts && replicated {
            (count_based_de(&records, &sample_names, &g1, &g2)?, "DESeq2-style NB-GLM Wald test")
        } else {
            let de = differential_expression(normalised, &g1, &g2);
            (de, if replicated { "Welch t-test" } else { "fold change only (no replicates)" })
        };
        de.truncate(opts.max_de_genes);
        summary.diff_expr = Some(de);
        summary.de_method = Some(method.to_string());
        let names = |g: &[usize]| g.iter().map(|&i| sample_names[i].clone()).collect();
        summary.de_groups = Some([names(&g1), names(&g2)]);
    }
    summary.sample_pca = sample_pca(normalised, &sample_names);
    summary.sample_count = n;
    summary.sample_names = sample_names;
    Ok(summary)
}

/// Genes entering the sample PCA, as in DESeq2's `plotPCA`.
const PCA_GENES: usize = 500;

/// PCA of the samples over the most variable genes on the log₂(x + 1) scale.
fn sample_pca(records: &[GeneRecord], names: &[String]) -> Option<SamplePca> {
    let n = names.len();
    if n < 3 {
        return None;
    }
    let mut rows: Vec<(f64, usize)> = records
        .iter()
        .enumerate()
        .map(|(i, r)| {
            let mean = r.samples.iter().map(|x| (x + 1.0).log2()).sum::<f64>() / n as f64;
            (r.samples.iter().map(|x| ((x + 1.0).log2() - mean).powi(2)).sum(), i)
        })
        .filter(|(variance, _)| *variance > 0.0)
        .collect();
    rows.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
    rows.truncate(PCA_GENES);

    let d = rows.len();
    let mut x = vec![0.0; n * d];
    for (j, (_, gene)) in rows.iter().enumerate() {
        for (i, v) in records[*gene].samples.iter().enumerate() {
            x[i * d + j] = (v + 1.0).log2();
        }
    }
    let pca = biomics_core::pca(&x, n, d, 2);
    (!pca.explained_variance_ratio.is_empty()).then(|| SamplePca {
        labels: names.to_vec(),
        points: pca.scores.iter().map(|s| [s[0], s.get(1).copied().unwrap_or(0.0)]).collect(),
        explained_variance_ratio: pca.explained_variance_ratio,
        n_genes: d,
    })
}

fn counts_per_million(records: &[GeneRecord], n_samples: usize) -> Vec<GeneRecord> {
    let mut library = vec![0.0f64; n_samples];
    for r in records {
        for (l, v) in library.iter_mut().zip(&r.samples) {
            *l += v;
        }
    }
    records
        .iter()
        .map(|r| GeneRecord {
            gene_id: r.gene_id.clone(),
            samples: r
                .samples
                .iter()
                .zip(&library)
                .map(|(v, l)| if *l > 0.0 { v / l * 1e6 } else { 0.0 })
                .collect(),
        })
        .collect()
}

/// Column indices of the two groups, or `None` when there is nothing to compare.
fn resolve_groups(
    names: &[String],
    requested: Option<&[Vec<String>; 2]>,
) -> Result<Option<[Vec<usize>; 2]>> {
    let Some(groups) = requested else {
        let split = names.len().div_ceil(2);
        return Ok((names.len() >= 2).then(|| [(0..split).collect(), (split..names.len()).collect()]));
    };
    let mut out = [Vec::new(), Vec::new()];
    for (wanted, idx) in groups.iter().zip(&mut out) {
        for name in wanted {
            match names.iter().position(|n| n == name) {
                Some(i) => idx.push(i),
                None => bail!(
                    "sample '{name}' is not a column of the expression matrix (available: {})",
                    names.join(", ")
                ),
            }
        }
    }
    if out.iter().any(Vec::is_empty) {
        bail!("both a control and a case group are needed for differential expression");
    }
    if let Some(&i) = out[0].iter().find(|i| out[1].contains(i)) {
        bail!("sample '{}' is in both groups", names[i]);
    }
    Ok(Some(out))
}

/// Negative-binomial differential expression restricted to the two groups.
fn count_based_de(
    records: &[GeneRecord],
    names: &[String],
    g1: &[usize],
    g2: &[usize],
) -> Result<Vec<DiffExprResult>> {
    // Samples outside both groups must not enter the design.
    let used: Vec<usize> = g1.iter().chain(g2).copied().collect();
    let counts: Vec<Vec<f64>> = records
        .iter()
        .map(|r| used.iter().map(|&i| r.samples[i]).collect())
        .collect();
    let ids: Vec<String> = records.iter().map(|r| r.gene_id.clone()).collect();
    let used_names: Vec<String> = used.iter().map(|&i| names[i].clone()).collect();
    let group0: Vec<usize> = (0..g1.len()).collect();
    let group1: Vec<usize> = (g1.len()..used.len()).collect();

    let analysis = deseq2::run_deseq2(&counts, &ids, &group0, &group1, &used_names)?;
    let mut de: Vec<DiffExprResult> = analysis
        .results
        .into_iter()
        .map(|r| DiffExprResult {
            gene_id: r.gene_id,
            log2_fold_change: r.log2_fold_change,
            mean_s1: r.mean_group0,
            mean_s2: r.mean_group1,
            p_value: r.p_value,
            padj: r.padj,
        })
        .collect();
    diffexpr::sort_results(&mut de);
    Ok(de)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn write(content: &str, tag: &str) -> std::path::PathBuf {
        let p = std::env::temp_dir().join(format!("mo_tx_{}_{tag}", std::process::id()));
        std::fs::write(&p, content).unwrap();
        p
    }

    /// 200 genes, 3+3 samples; the case libraries are sequenced twice as deep
    /// and G0–G9 are truly 8-fold up.
    fn count_matrix() -> String {
        let mut s = String::from("gene\tc1\tc2\tc3\tt1\tt2\tt3\n");
        for g in 0..200 {
            let base = 100.0 + (g * 37 % 400) as f64;
            let fc = if g < 10 { 8.0 } else { 1.0 };
            s.push_str(&format!("G{g}"));
            for j in 0..6 {
                let noise = 1.0 + (((g * 7 + j * 13) % 11) as f64 - 5.0) / 50.0;
                let depth = if j < 3 { 1.0 } else { 2.0 * fc };
                s.push_str(&format!("\t{}", (base * noise * depth).round()));
            }
            s.push('\n');
        }
        s
    }

    #[test]
    fn raw_counts_are_corrected_for_sequencing_depth() {
        let p = write(&count_matrix(), "counts");
        let opts = TranscriptomicsOptions { raw_counts: true, ..Default::default() };
        let s = analyze_tsv_with(&p, &opts, None).unwrap();
        let hits = significant_de_genes(s.diff_expr.as_ref().unwrap(), &DeThresholds::default());
        assert_eq!(hits.len(), 10, "{hits:?}");
        assert!(hits.iter().all(|g| g[1..].parse::<u32>().unwrap() < 10));
        assert!(s.de_method.unwrap().contains("DESeq2"));

        // Treating counts as TPM mistakes the depth difference for biology.
        let naive = analyze_tsv(&p, None).unwrap();
        let hits = significant_de_genes(naive.diff_expr.as_ref().unwrap(), &DeThresholds::default());
        assert!(hits.len() > 10);
        let _ = std::fs::remove_file(p);
    }

    #[test]
    fn sample_pca_separates_the_groups() {
        let p = write(&count_matrix(), "pca");
        let opts = TranscriptomicsOptions { raw_counts: true, ..Default::default() };
        let pca = analyze_tsv_with(&p, &opts, None).unwrap().sample_pca.unwrap();
        let _ = std::fs::remove_file(p);
        assert_eq!((pca.labels[0].as_str(), pca.points.len()), ("c1", 6));
        let x: Vec<f64> = pca.points.iter().map(|p| p[0]).collect();
        assert!(x[..3].iter().all(|a| x[3..].iter().all(|b| a * b < 0.0)), "{x:?}");
        assert!(pca.explained_variance_ratio[0] > 0.5);
    }

    #[test]
    fn summary_without_replicates_survives_a_json_round_trip() {
        let p = write("g\ta\tb\nX\t1\t99\n", "nan");
        let s = analyze_tsv(&p, None).unwrap();
        let _ = std::fs::remove_file(p);
        let back: TranscriptomicsSummary =
            serde_json::from_str(&serde_json::to_string(&s).unwrap()).unwrap();
        assert!(back.diff_expr.unwrap()[0].padj.is_nan());
    }

    #[test]
    fn named_groups_select_and_validate_columns() {
        let p = write("g\ta\tb\tc\nX\t1\t99\t64\n", "groups");
        let run = |g1: &str, g2: &str| {
            let opts = TranscriptomicsOptions {
                groups: Some([vec![g1.into()], vec![g2.into()]]),
                ..Default::default()
            };
            analyze_tsv_with(&p, &opts, None)
        };
        let s = run("a", "c").unwrap();
        let de = &s.diff_expr.unwrap()[0];
        assert_eq!((de.mean_s1, de.mean_s2), (1.0, 64.0));
        assert!(run("a", "zzz").is_err());
        assert!(run("a", "a").is_err());
        let _ = std::fs::remove_file(p);
    }
}
