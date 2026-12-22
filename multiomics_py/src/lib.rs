//! Python bindings for multiomics (PyO3).
//!
//! Every function returns a JSON string; the Python package
//! `multiomics_py` decodes it into dicts and lists.

use std::path::Path;

use anyhow::{anyhow, bail, Result};
use epigenomics_core::{EpigenomicsOptions, EpigenomicsSummary};
use genomics_core::{GenomicsOptions, GenomicsSummary, VcfOptions};
use integration_layer::{run_integration_with, IntegrationOptions, Modalities, KEGG_PATHWAYS};
use pyo3::exceptions::PyRuntimeError;
use pyo3::prelude::*;
use serde::de::DeserializeOwned;
use serde::Serialize;
use transcriptomics_core::{TranscriptomicsOptions, TranscriptomicsSummary};

/// Run `f` without holding the GIL and encode its result.
fn json<T: Serialize>(py: Python<'_>, f: impl FnOnce() -> Result<T> + Send) -> PyResult<String> {
    py.detach(|| f().and_then(|v| Ok(serde_json::to_string(&v)?)))
        .map_err(|e| PyRuntimeError::new_err(format!("{e:#}")))
}

fn vcf_options(sample: Option<String>, include_filtered: bool) -> GenomicsOptions {
    GenomicsOptions { vcf: VcfOptions { sample, include_filtered }, ..Default::default() }
}

fn tsv_options(
    raw_counts: bool,
    control: Option<Vec<String>>,
    case: Option<Vec<String>>,
) -> Result<TranscriptomicsOptions> {
    let groups = match (control, case) {
        (Some(a), Some(b)) => Some([a, b]),
        (None, None) => None,
        _ => bail!("control_samples and case_samples must be given together"),
    };
    Ok(TranscriptomicsOptions { raw_counts, groups, ..Default::default() })
}

#[pyfunction]
#[pyo3(signature = (path, sample = None, include_filtered = false))]
fn analyze_vcf(py: Python<'_>, path: &str, sample: Option<String>, include_filtered: bool) -> PyResult<String> {
    let opts = vcf_options(sample, include_filtered);
    json(py, || genomics_core::analyze_vcf_with(Path::new(path), &opts, None))
}

#[pyfunction]
#[pyo3(signature = (path, raw_counts = false, control_samples = None, case_samples = None))]
fn analyze_tsv(
    py: Python<'_>,
    path: &str,
    raw_counts: bool,
    control_samples: Option<Vec<String>>,
    case_samples: Option<Vec<String>>,
) -> PyResult<String> {
    json(py, || {
        let opts = tsv_options(raw_counts, control_samples, case_samples)?;
        transcriptomics_core::analyze_tsv_with(Path::new(path), &opts, None)
    })
}

#[pyfunction]
#[pyo3(signature = (path, chronological_age = None))]
fn analyze_bed(py: Python<'_>, path: &str, chronological_age: Option<f64>) -> PyResult<String> {
    let opts = EpigenomicsOptions { chronological_age, ..Default::default() };
    json(py, || epigenomics_core::analyze_bed_with(Path::new(path), &opts, None))
}

#[pyfunction]
#[pyo3(signature = (genes, min_overlap = 2, background = None))]
fn enrich_pathways(
    py: Python<'_>,
    genes: Vec<String>,
    min_overlap: usize,
    background: Option<Vec<String>>,
) -> PyResult<String> {
    json(py, || Ok(integration_layer::enrichment_analysis(&genes, min_overlap, background.as_deref())))
}

#[pyfunction]
#[pyo3(signature = (ranked, gmt = None, min_size = 5, max_size = 500, n_perm = 1000))]
fn gsea_preranked(
    py: Python<'_>,
    ranked: Vec<(String, f64)>,
    gmt: Option<String>,
    min_size: usize,
    max_size: usize,
    n_perm: usize,
) -> PyResult<String> {
    json(py, || {
        if ranked.is_empty() {
            bail!("ranked list is empty");
        }
        let custom = gmt.map(|p| integration_layer::parse_gmt(Path::new(&p))).transpose()?;
        let members: Vec<Vec<&str>> =
            custom.iter().flatten().map(|p| p.genes.iter().map(String::as_str).collect()).collect();
        let sets: Vec<(&str, &str, &[&str])> = match &custom {
            Some(sets) => {
                sets.iter().zip(&members).map(|(p, g)| (p.name.as_str(), p.name.as_str(), g.as_slice())).collect()
            }
            None => KEGG_PATHWAYS.iter().map(|p| (p.id, p.name, p.genes)).collect(),
        };
        Ok(integration_layer::gsea_preranked(&ranked, &sets, min_size, max_size, n_perm))
    })
}

#[pyfunction]
#[pyo3(signature = (vcf = None, tsv = None, bed = None, no_ml = false, raw_counts = false))]
fn run_full_pipeline(
    py: Python<'_>,
    vcf: Option<&str>,
    tsv: Option<&str>,
    bed: Option<&str>,
    no_ml: bool,
    raw_counts: bool,
) -> PyResult<String> {
    json(py, || {
        if vcf.or(tsv).or(bed).is_none() {
            bail!("at least one input file is needed");
        }
        let (g, t, e) = std::thread::scope(|s| {
            let g = s.spawn(|| vcf.map(|p| genomics_core::analyze_vcf(Path::new(p), None)).transpose());
            let t = s.spawn(|| {
                let opts = tsv_options(raw_counts, None, None)?;
                tsv.map(|p| transcriptomics_core::analyze_tsv_with(Path::new(p), &opts, None)).transpose()
            });
            let e = s.spawn(|| bed.map(|p| epigenomics_core::analyze_bed(Path::new(p), None)).transpose());
            (g.join(), t.join(), e.join())
        });
        let g = g.map_err(|_| anyhow!("genomics analysis panicked"))??;
        let t = t.map_err(|_| anyhow!("transcriptomics analysis panicked"))??;
        let e = e.map_err(|_| anyhow!("epigenomics analysis panicked"))??;
        integrate(g, t, e, no_ml)
    })
}

#[pyfunction]
#[pyo3(signature = (genomics_json = None, transcr_json = None, epigen_json = None, no_ml = false))]
fn run_integration_from_json(
    py: Python<'_>,
    genomics_json: Option<&str>,
    transcr_json: Option<&str>,
    epigen_json: Option<&str>,
    no_ml: bool,
) -> PyResult<String> {
    fn read<T: DeserializeOwned>(json: Option<&str>) -> Result<Option<T>> {
        Ok(json.map(serde_json::from_str).transpose()?)
    }
    json(py, || integrate(read(genomics_json)?, read(transcr_json)?, read(epigen_json)?, no_ml))
}

fn integrate(
    g: Option<GenomicsSummary>,
    t: Option<TranscriptomicsSummary>,
    e: Option<EpigenomicsSummary>,
    skip_ml: bool,
) -> Result<integration_layer::IntegrationSummary> {
    let m = Modalities { genomics: g.as_ref(), transcriptomics: t.as_ref(), epigenomics: e.as_ref() };
    run_integration_with(m, &IntegrationOptions { skip_ml, ..Default::default() })
}

/// Compiled part of the Python package `multiomics_py`.
#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", env!("CARGO_PKG_VERSION"))?;
    m.add_function(wrap_pyfunction!(analyze_vcf, m)?)?;
    m.add_function(wrap_pyfunction!(analyze_tsv, m)?)?;
    m.add_function(wrap_pyfunction!(analyze_bed, m)?)?;
    m.add_function(wrap_pyfunction!(enrich_pathways, m)?)?;
    m.add_function(wrap_pyfunction!(gsea_preranked, m)?)?;
    m.add_function(wrap_pyfunction!(run_full_pipeline, m)?)?;
    m.add_function(wrap_pyfunction!(run_integration_from_json, m)?)?;
    Ok(())
}
