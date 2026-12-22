"""Python bindings for multiomics.

Every function returns plain ``dict`` / ``list`` objects whose keys mirror the
summary structs of the Rust crates, and raises ``RuntimeError`` on bad input.

>>> import multiomics_py as mo
>>> genomics = mo.analyze_vcf("variants.vcf.gz")
>>> transcr  = mo.analyze_tsv("counts.tsv", raw_counts=True)
>>> epigen   = mo.analyze_bed("meth.bed")
>>> result   = mo.run_full_pipeline("variants.vcf", "tpm.tsv", "meth.bed")
>>> enriched = mo.enrich_pathways(["TP53", "KRAS", "BRCA1"])
"""

from __future__ import annotations

import json
from collections.abc import Iterable, Sequence
from os import PathLike, fspath
from typing import Any, Union

from multiomics_py import _core

__version__: str = _core.__version__
__all__ = [
    "analyze_vcf",
    "analyze_tsv",
    "analyze_bed",
    "enrich_pathways",
    "gsea_preranked",
    "run_full_pipeline",
    "run_integration_from_json",
]

Path = Union[str, "PathLike[str]"]


def _path(path: Path | None) -> str | None:
    return None if path is None else fspath(path)


def analyze_vcf(
    path: Path, sample: str | None = None, include_filtered: bool = False
) -> dict[str, Any]:
    """Analyse a VCF file, plain or gzip-compressed.

    ``sample`` picks the sample column (default: the tumor sample, else the
    first). Records with a failing FILTER are skipped unless
    ``include_filtered`` is set.
    """
    return json.loads(_core.analyze_vcf(fspath(path), sample, include_filtered))


def analyze_tsv(
    path: Path,
    raw_counts: bool = False,
    control_samples: Sequence[str] | None = None,
    case_samples: Sequence[str] | None = None,
) -> dict[str, Any]:
    """Analyse a genes-by-samples expression matrix (TPM, or raw counts).

    Differential expression compares ``case_samples`` with ``control_samples``;
    by default the first half of the columns is the control group. TPM uses a
    Welch t-test, raw counts a negative-binomial model.
    """
    control = None if control_samples is None else list(control_samples)
    case = None if case_samples is None else list(case_samples)
    return json.loads(_core.analyze_tsv(fspath(path), raw_counts, control, case))


def analyze_bed(path: Path, chronological_age: float | None = None) -> dict[str, Any]:
    """Analyse a methylation file (bedGraph, BED6, Bismark .cov or bedMethyl)."""
    return json.loads(_core.analyze_bed(fspath(path), chronological_age))


def enrich_pathways(
    genes: Iterable[str], min_overlap: int = 2, background: Iterable[str] | None = None
) -> list[dict[str, Any]]:
    """Over-representation of ``genes`` in the built-in core pathway lists.

    ``background`` holds all genes that could have been found; without it, the
    union of the pathways is used. Sorted by adjusted p-value.
    """
    universe = None if background is None else list(background)
    return json.loads(_core.enrich_pathways(list(genes), min_overlap, universe))


def gsea_preranked(
    ranked: Iterable[tuple[str, float]],
    gmt: Path | None = None,
    min_size: int = 5,
    max_size: int = 500,
    n_perm: int = 1000,
) -> list[dict[str, Any]]:
    """Pre-ranked GSEA of ``(gene, metric)`` pairs, in any order.

    Tests the gene sets of the ``gmt`` file, or the built-in pathways without
    one. Small p-values are estimated by adaptive multilevel sampling.
    """
    pairs = [(gene, float(metric)) for gene, metric in ranked]
    return json.loads(_core.gsea_preranked(pairs, _path(gmt), min_size, max_size, n_perm))


def run_full_pipeline(
    vcf: Path | None = None,
    tsv: Path | None = None,
    bed: Path | None = None,
    no_ml: bool = False,
    raw_counts: bool = False,
) -> dict[str, Any]:
    """Analyse the given files and integrate the results.

    Any of the three may be left out. ``no_ml`` skips the correlations and the
    joint factor analysis.
    """
    return json.loads(
        _core.run_full_pipeline(_path(vcf), _path(tsv), _path(bed), no_ml, raw_counts)
    )


def run_integration_from_json(
    genomics_json: str | None = None,
    transcr_json: str | None = None,
    epigen_json: str | None = None,
    no_ml: bool = False,
) -> dict[str, Any]:
    """Integrate summaries computed earlier, given as JSON strings."""
    return json.loads(
        _core.run_integration_from_json(genomics_json, transcr_json, epigen_json, no_ml)
    )
