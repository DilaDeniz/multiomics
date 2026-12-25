# Changelog

## Unreleased

### Added

- Differentially methylated regions when `--compare-epigenomics` is given, in the report and in `dmrs.tsv`. The settings are `dmr_window_bp`, `dmr_min_sites` and `dmr_max_padj` in the `[compare]` section of the configuration file.
- Doublet detection for single cells: score and call per cell in `single_cells.tsv`. `--remove-doublets` leaves the called cells out of the clustering, `--doublet-rate` sets the expected fraction.
- `--regions` takes the target BED file of an exome or panel. Variants outside are left out, and TMB and MSI use the size of the regions.
- Heterozygous/homozygous ratio, insertions and deletions, and the sex chromosomes suggested by the genotypes.
- `--compare-genomics` reports whether both files come from the same person.

### Changed

- The library function `scrna_core::detect_doublets` takes raw counts. The old version added logarithms of counts and was not used by the program.

## 0.2.0

Results of 0.1.0 should be recomputed: several of its analyses were wrong.

### Corrected

- Epigenetic clock: the coefficients in 0.1.0 were not those of Horvath (2013). The published ones are used now.
- Polygenic scores: the built-in variant table of 0.1.0 was not taken from published scores and is gone. Pass a PGS Catalog scoring file with `--prs-scores`.
- GSEA p-values, correlation between modalities, sample PCA and joint factors.
- Somatic calling from tumor/normal BAM files, which could not find real mutations.
- Gene counting from BAM files: reads near nested genes, introns, read pairs and the reported assignment rate.
- Single-cell size factors, clustering and UMAP. Results are now the same on every run.
- Human VCF files with `chr` names are no longer taken for mouse.
- mzML files with shared parameter groups. Damaged files and MS-Numpress compression are reported as errors.
- The Python package can be imported; the Nextflow workflow and JSON-only runs of the Snakemake workflow work.

### Added

- Methylation input as bedGraph, BED6, Bismark coverage or bedMethyl, and gzip for all text inputs.
- `--prs-scores`, `--sample`, `--include-filtered`, `--chronological-age`, `--strandedness`, `--control-samples`, `--case-samples` and `--leiden-resolution`.
- Result tables: `differential_expression.tsv`, `gene_counts.tsv`, `single_cells.tsv`, `psms.tsv` and `somatic.vcf`.
- A version that runs [in the browser](https://diladeniz.github.io/multiomics/).
- Mutational signatures over 96 channels and the MSIseq rule, with `--reference`.

### Changed

- New HTML report.
- The Python package and the MultiQC plugin are now named `multiomics_py` and `multiqc_multiomics`.
- Every input is optional. If one analysis fails, the others still run and the exit status is 1.
- Analyses that did not run are absent from the JSON file instead of filled with zeros.
- The report follows the light or dark setting of the reader's system unless `color_scheme` is set.
- Findings no longer suggest treatments.
- Building needs Rust 1.91 or newer.
