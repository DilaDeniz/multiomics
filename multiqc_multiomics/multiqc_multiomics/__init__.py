"""MultiQC module for the ``multiqc_multiomics.json`` files of multiomics.

A sample is named after the output directory that holds its file. Modalities
that were not analysed are missing from the file and left out of the report.
"""

from __future__ import annotations

import html
import json
import logging
import os
from typing import Any

from multiqc import config
from multiqc.base_module import BaseMultiqcModule, ModuleNoSamplesFound
from multiqc.plots import bargraph, table

log = logging.getLogger(__name__)

_SEARCH = {"multiomics": {"fn": "multiqc_multiomics.json"}}
_LEVELS = {"Info": "#6c757d", "Warning": "#b26a00", "Critical": "#dc3545"}


def register() -> None:
    """Hook run by MultiQC at start-up: register the search pattern."""
    config.update_dict(config.sp, _SEARCH)
    if "multiomics" not in config.module_order:
        config.module_order.append("multiomics")
    # Below MultiQC's default limits a report with many variants is skipped.
    config.log_filesize_limit = max(config.log_filesize_limit, 500_000_000)


class MultiqcModule(BaseMultiqcModule):
    def __init__(self) -> None:
        super().__init__(
            name="multiomics",
            anchor="multiomics",
            href="https://github.com/DilaDeniz/multiomics",
            info="Integrated analysis of variants, expression and methylation.",
        )
        reports: dict[str, dict[str, Any]] = {}
        for f in self.find_log_files("multiomics"):
            try:
                data = json.loads(f["f"])
            except ValueError as e:
                log.warning("Cannot parse %s: %s", os.path.join(f["root"], f["fn"]), e)
                continue
            directory = os.path.basename(os.path.abspath(f["root"]))
            name = self.clean_s_name(directory, f)
            if name in reports:
                log.warning("Duplicate sample name '%s': the later report is used", name)
            reports[name] = data
            self.add_data_source(f, name)
            version = data.get("metadata", {}).get("version")
            if version:
                self.add_software_version(str(version), name)

        self.reports = self.ignore_samples(reports)
        if not self.reports:
            raise ModuleNoSamplesFound
        log.info("Found %d reports", len(self.reports))

        self._general_stats()
        self._variants()
        self._methylation()
        self._biomarkers()
        self._insights()
        self.write_data_file(self._stats(), "multiqc_multiomics_general")

    def _part(self, key: str) -> dict[str, dict[str, Any]]:
        """Section ``key`` of every report that has it."""
        return {s: d[key] for s, d in self.reports.items() if d.get(key)}

    def _stats(self) -> dict[str, dict[str, Any]]:
        return {
            sample: {k: v for entry in d.get("report_general_stats_data", []) for row in entry.values() for k, v in row.items()}
            for sample, d in self.reports.items()
        }

    def _general_stats(self) -> None:
        headers = {
            "total_variants": {
                "title": "Variants",
                "description": "Variants that pass the filters",
                "scale": "Blues",
                "format": "{:,.0f}",
            },
            "titv_ratio": {
                "title": "Ti/Tv",
                "description": "Transitions per transversion (about 2.0 for human genomes, 3.0 for exomes)",
                "min": 0,
                "scale": "PuBu",
                "format": "{:,.2f}",
            },
            "expressed_genes": {
                "title": "Expressed genes",
                "description": "Genes at or above the expression threshold (default 1 TPM)",
                "scale": "Greens",
                "format": "{:,.0f}",
            },
            "global_methylation_pct": {
                "title": "Methylation",
                "description": "Mean methylation of all measured CpG sites",
                "min": 0,
                "max": 100,
                "suffix": "%",
                "scale": "Oranges",
                "format": "{:,.1f}",
            },
        }
        self.general_stats_addcols(self._stats(), headers)

    def _variants(self) -> None:
        genomics = self._part("multiomics_genomics")
        if not genomics:
            return
        types = {
            s: {"SNVs": g["snp_count"], "Indels": g["indel_count"], "Other": g["total_variants"] - g["snp_count"] - g["indel_count"]}
            for s, g in genomics.items()
        }
        per_chrom = {s: {c: d["total"] for c, d in g.get("per_chrom", {}).items()} for s, g in genomics.items()}
        chroms = sorted({c for row in per_chrom.values() for c in row}, key=_chrom_key)
        self.add_section(
            name="Variants",
            anchor="multiomics-variants",
            description="Variants per sample, by type and by chromosome.",
            plot=bargraph.plot(
                [types, per_chrom],
                [["SNVs", "Indels", "Other"], chroms],
                {
                    "id": "multiomics_variants",
                    "title": "multiomics: Variants",
                    "ylab": "Variants",
                    "data_labels": [{"name": "Type"}, {"name": "Chromosome"}],
                },
            ),
        )

    def _methylation(self) -> None:
        rows = {
            s: {c: v for c, v in e.get("per_chrom_methylation", {}).items()}
            for s, e in self._part("multiomics_epigenomics").items()
        }
        rows = {s: r for s, r in rows.items() if r}
        if not rows:
            return
        headers = {
            c: {"title": c, "min": 0, "max": 100, "suffix": "%", "scale": "Oranges", "format": "{:,.1f}"}
            for c in sorted({c for r in rows.values() for c in r}, key=_chrom_key)
        }
        self.add_section(
            name="Methylation by chromosome",
            anchor="multiomics-methylation",
            description="Mean methylation of the measured CpG sites.",
            plot=table.plot(
                rows, headers, {"id": "multiomics_methylation", "title": "multiomics: Methylation by chromosome"}
            ),
        )

    def _biomarkers(self) -> None:
        rows = {}
        for s, g in self._part("multiomics_genomics").items():
            tmb, msi, hrd = (g.get(k) or {} for k in ("tmb", "msi", "hrd"))
            row = {
                "tmb": tmb.get("tmb"),
                "tmb_class": tmb.get("tmb_class"),
                "msi_class": msi.get("msi_class"),
                "hrd_class": hrd.get("hrd_class"),
            }
            row = {k: v for k, v in row.items() if v is not None}
            if row:
                rows[s] = row
        if not rows:
            return
        headers = {
            "tmb": {"title": "Mutations per Mb", "min": 0, "scale": "Reds", "format": "{:,.2f}"},
            "tmb_class": {"title": "TMB"},
            "msi_class": {"title": "MSI"},
            "hrd_class": {"title": "HRD"},
        }
        self.add_section(
            name="Cancer biomarkers",
            anchor="multiomics-biomarkers",
            description="Meaningful for somatic variant calls only. For research use only.",
            plot=table.plot(rows, headers, {"id": "multiomics_biomarkers", "title": "multiomics: Cancer biomarkers"}),
        )

    def _insights(self) -> None:
        parts = []
        for sample, data in self._part("multiomics_integration").items():
            items = "".join(
                f'<li style="border-left:4px solid {_LEVELS.get(i["level"], "#6c757d")};padding:4px 8px;margin:4px 0">'
                f"<strong>{html.escape(i['level'])}</strong> {html.escape(i['message'])}</li>"
                for i in data.get("insights", [])
            )
            if items:
                parts.append(f'<h4>{html.escape(sample)}</h4><ul style="list-style:none;padding:0">{items}</ul>')
        if parts:
            self.add_section(
                name="Findings",
                anchor="multiomics-findings",
                description="Notable results, most severe first.",
                content="".join(parts),
            )


def _chrom_key(chrom: str) -> tuple[int, int, str]:
    """Order chr1 … chr22, chrX, chrY, chrM, then everything else."""
    c = chrom.removeprefix("chr")
    if c.isdigit():
        return (0, int(c), "")
    return (1, {"X": 0, "Y": 1, "M": 2, "MT": 2}.get(c, 3), c)
