# multiomics

[![License: Apache-2.0](https://img.shields.io/badge/License-Apache%202.0-blue.svg)](LICENSE)
[![Rust](https://img.shields.io/badge/Rust-1.91%2B-orange.svg)](https://www.rust-lang.org)

**[Try it in the browser](https://diladeniz.github.io/multiomics/)**: nothing to install, and your files stay on your device.

A fast, parallel multi-omics analysis CLI written in Rust. Feed it any subset of genomics (VCF), transcriptomics (TSV), epigenomics (BED), proteomics (mzML), single-cell RNA (10x MEX), ATAC-seq, CNV and BAM files, and get back an integrated HTML report, a MultiQC-compatible JSON file, and a live terminal dashboard.

```
┌ multiomics ──────────────────────────────────────────────────────────────────┐
│ Reading the input files     00:01:23                                         │
│┌ Progress ───────────────────────────┐┌ Findings ───────────────────────────┐│
││█Genomics███████ 82%  58432/s        ││[INFO] Ti/Tv 2.14                    ││
││ Transcriptomics no input            ││[WARN] TMB-H: 14.2 mut/Mb            ││
││ Epigenomics     12%  91022/s        ││                                     ││
││ Integration     0%                  ││                                     ││
│└─────────────────────────────────────┘└─────────────────────────────────────┘│
│ q: abort                                                                     │
└──────────────────────────────────────────────────────────────────────────────┘
```

**For research use only.** The biomarkers below are computed from the files you supply and are not a diagnostic test.

---

## Features

### Analysis modules

| Module | Input | What it computes |
|---|---|---|
| **Genomics** | VCF | Ti/Tv ratio, variants per chromosome, allele-fraction histogram, high-impact genes (SnpEff/VEP annotation), unique positions, heterozygous/homozygous ratio, sex chromosomes |
| **Transcriptomics** | TSV (genes × samples) | Expressed genes, sample PCA, differential expression: Welch t-test on log₂ TPM, or a DESeq2-style negative-binomial test with `--raw-counts` |
| **Epigenomics** | bedGraph, BED6, Bismark `.cov`, bedMethyl | Global and per-chromosome methylation, hyper/hypomethylated regions, CpG islands, Horvath clock |
| **Proteomics** | mzML + FASTA | Database search, PSM/peptide/protein counts at a chosen FDR, phosphopeptides |
| **Single-cell RNA** | 10x MEX directory | QC, doublet detection, pooled size factors, variable genes, Leiden clustering, UMAP, marker genes |
| **ATAC-seq** | narrowPeak | Peak count, signal, open chromatin per chromosome |
| **CNV** | VCF with copy-number calls | Ploidy, altered genome fraction, strong changes per gene |
| **Somatic calling** | tumor + normal BAM | SNVs with tumor and normal log-odds scores, written as VCF |
| **Gene quantification** | BAM + GTF/GFF3 | Exon-level fragment counts per gene (htseq-count "union" rules), stranded or not |
| **FASTQ QC** | FASTQ | Read count, length, GC %, Q30 % |
| **Integration** | any two or more | Spearman correlation across genes, joint factors (MOFA-like), pathway enrichment, GSEA, gene states, conflicting signals |

### Cancer genomics

These assume **somatic** calls. A germline VCF is recognised by its variant count and reported as indeterminate.

| Analysis | What it does |
|---|---|
| **Tumor mutational burden** | Variants per Mb; territory from `--regions`, set with `--tmb-genome-mb`, or detected (WGS 2800 Mb, WES 35 Mb). TMB-H from 10 per Mb |
| **Microsatellite instability** | With `--reference`: indels in simple repeats per Mb (MSIseq rule). Without: a heuristic on homopolymer indels |
| **Mutational signatures** | With `--reference`: 96-channel spectrum fitted to COSMIC v3.3 by non-negative least squares. Without: the six substitution types only |
| **HRD** | Indel size spectrum, plus microhomology at deletions with `--reference` |
| **Kataegis** | At least 6 consecutive mutations with a geometric mean distance below 1000 bp |
| **Loss of heterozygosity** | Median deviation of the allele fraction from 0.5 per chromosome |
| **Tumor purity** | From the allele-fraction mode, cross-checked with methylation |
| **Polygenic scores** | Any scoring file of the [PGS Catalog](https://www.pgscatalog.org) with `--prs-scores`; genome build and alleles are checked |
| **Immune evasion** | Heuristic on checkpoint-gene and B2M expression; not clinically validated |

### Comparison of two samples

| Analysis | What it does |
|---|---|
| **Differentially methylated regions** | Moderated paired t-test in windows of 1000 bp, Benjamini-Hochberg correction, adjacent windows joined. With one sample per group, the p-values describe how consistent a change is along the region, not how it varies between individuals |
| **Same donor or not** | Agreement of the genotypes at shared autosomal SNVs: at least 90 % means the same person, at most 75 % different people. Needs germline genotypes in both files |
| **Variants, expression, open chromatin** | What is found in one sample only |

### Integration

| Analysis | What it does |
|---|---|
| **Pathway enrichment** | Fisher's exact test with a measured-gene background, against short built-in pathway lists and your own `--gmt` file |
| **GSEA** | Pre-ranked on the differential expression, with multilevel sampling for small p-values |
| **Joint factors** | Shared variation of the modalities, with genes as observations |
| **Gene states** | Active, silenced, poised, bivalent, variant-driven or paradoxical, from expression, methylation and variants |

The built-in pathway lists hold core genes only. For complete gene sets, download a GMT file, for example from [MSigDB](https://www.gsea-msigdb.org).

---

## Installation

### Requirements

- Rust 1.91 or newer — install via [rustup.rs](https://rustup.rs)
- A C linker (usually already present; on Windows install [Build Tools for Visual Studio](https://visualstudio.microsoft.com/visual-cpp-build-tools/))

### Build (CPU only — works everywhere)

```bash
git clone https://github.com/diladeniz/multiomics.git
cd multiomics
cargo build --release --bin multiomics
# binary at: target/release/multiomics
```

### Build with GPU acceleration

GPU support uses [wgpu](https://wgpu.rs) and runs on any modern GPU via Vulkan (Linux/Windows), Metal (macOS), or DX12 (Windows). No CUDA required.

It accelerates the k-nearest-neighbour step of UMAP for single-cell datasets with 5 000+ cells.

```bash
cargo build --release --bin multiomics --features gpu
```

### Build everything (ATAC + CNV + longread + GPU)

```bash
cargo build --release --bin multiomics --features full,gpu
```

### Install to PATH

```bash
cargo install --path cli                    # CPU only
cargo install --path cli --features gpu     # with GPU
```

---

## Quick start

```bash
# Any subset of the inputs works
multiomics \
  --genomics sample.vcf \
  --transcriptomics expression.tsv \
  --epigenomics methylation.bed \
  --output ./results

# JSON only (no TUI, no HTML) — good for automated pipelines
multiomics \
  --genomics sample.vcf \
  --transcriptomics expression.tsv \
  --epigenomics methylation.bed \
  --json \
  --output ./results

# Cancer exome: only variants in the target regions, whose size sets the TMB
multiomics \
  --genomics tumor.vcf \
  --transcriptomics rna.tsv \
  --epigenomics wgbs.bed \
  --reference GRCh38.fasta \
  --regions exome_targets.bed \
  --output ./cancer_results

# Somatic calls from a tumor/normal pair
multiomics \
  --tumor-bam tumor.bam \
  --normal-bam normal.bam \
  --output ./somatic

# Polygenic score (scoring file from the PGS Catalog, same genome build as the VCF)
multiomics \
  --genomics germline.vcf.gz \
  --prs-scores PGS000001_hmPOS_GRCh38.txt.gz \
  --output ./prs

# Methylation of a tumor against its normal: regions in dmrs.tsv
multiomics \
  --epigenomics tumor.bismark.cov.gz \
  --compare-epigenomics normal.bismark.cov.gz \
  --preset cancer \
  --output ./dmrs

# Single-cell RNA without doublets
multiomics \
  --scrna /path/to/10x_mex_dir \
  --remove-doublets \
  --output ./sc_results

# Proteomics database search at 1% FDR
multiomics \
  --proteomics run1.mzML run2.mzML \
  --fasta human_proteome.fasta \
  --proteomics-fdr 0.01 \
  --output ./prot_results

# Full multi-omics tumor run
multiomics \
  --genomics tumor.vcf \
  --transcriptomics rna.tsv \
  --epigenomics wgbs.bed \
  --reference GRCh38.fasta \
  --atac peaks.narrowPeak \
  --cnv cnv.vcf \
  --scrna mex/ \
  --proteomics ms1.mzML ms2.mzML \
  --fasta proteome.fasta \
  --preset cancer \
  --output ./full_results
```

---

## Cancer workflow

A typical somatic tumor analysis:

```bash
multiomics \
  --genomics somatic_calls.vcf \
  --transcriptomics tumor_rna.tsv \
  --epigenomics wgbs.bed \
  --reference GRCh38.fasta \
  --preset cancer \
  --output ./tumor_report
```

With `--reference`, the variants are checked against the FASTA first; if they do not match, the reference-guided analyses are skipped and the run says so. A VCF with several samples uses the tumor column (`##tumor_sample` or a name containing "tumor"); choose another with `--sample`.

---

## Input formats

All text inputs may be gzip- or bgzip-compressed.

| Flag | Format |
|---|---|
| `--genomics` | VCF 4.x. Records with a failing FILTER are left out unless `--include-filtered` is given; gVCF reference blocks and homozygous-reference genotypes are never counted. Genes and impact come from `ANN` (SnpEff) or `CSQ` (VEP). |
| `--transcriptomics` | Tab-separated matrix: first row = sample names, first column = gene symbol, values = TPM (or raw counts with `--raw-counts`). Log-transformed matrices are rejected. |
| `--epigenomics` | bedGraph (percent or fraction), BED5/BED6 with a 0–1000 score, Bismark `.cov`, or ENCODE bedMethyl / `modkit pileup`. The layout is detected. For gene-level integration, put gene symbols in the BED name column. |
| `--regions` | BED with the target regions, on the same assembly as the VCF. Also applied to `--compare-genomics`, not to `--prs-scores`. |
| `--reference` | FASTA of the assembly the variants were called on. |
| `--prs-scores` | PGS Catalog scoring file, preferably the harmonised one. May be repeated. |
| `--atac` | ENCODE narrowPeak (BED6+4). |
| `--cnv` | VCF with `CN`, `LOG2` or `SVTYPE`. |
| `--scrna` | 10x Genomics MEX directory: `matrix.mtx`, `barcodes.tsv` and `features.tsv` (or `genes.tsv`). |
| `--proteomics` | One or more mzML files. |
| `--proteomics-dir` | Directory of `*.mzML` files — scanned automatically. |
| `--fasta` | Protein FASTA for proteomics search. |
| `--bam` | BAM for gene quantification (requires `--gtf`). |
| `--gtf` | GTF or GFF3 annotation. |
| `--fastq` | FASTQ for read-level QC. |
| `--gmt` | Gene-set file in GMT format (name, description, genes…). |

---

## Output files

All files are written to `--output` (default: `./multiomics_out`).

| File | Description |
|---|---|
| `report.html` | Self-contained HTML report — inline SVG charts, no external dependencies, opens in any browser. |
| `multiqc_multiomics.json` | All results as JSON. The [MultiQC plugin](multiqc_multiomics) in this repository reads it. Analyses that did not run are absent. |
| `differential_expression.tsv` | Fold change and p-values of all tested genes. |
| `somatic.vcf` | Somatic calls and filtered candidates from `--tumor-bam`. |
| `gene_counts.tsv` | Fragments per gene from `--bam`. |
| `single_cells.tsv` | Cluster, UMAP coordinates and doublet score of each cell from `--scrna`. |
| `dmrs.tsv` | Differentially methylated regions from `--compare-epigenomics`, with BED coordinates. |
| `psms.tsv` | Peptide-spectrum matches from `--proteomics`. |
| `multiomics.log` | Log of the run, when the terminal dashboard is shown. |

If an analysis fails, the others still run and the report is written; the failure is shown in the report and the exit status is 1.

---

## All CLI flags

### Primary inputs

| Flag | Description |
|---|---|
| `--genomics FILE` | VCF for variant analysis |
| `--sample NAME` | VCF sample column (default: the tumor sample, else the first) |
| `--include-filtered` | Also use variants that fail FILTER |
| `--regions FILE` | BED with the target regions of an exome or panel |
| `--prs-scores FILE` | PGS Catalog scoring file; may be repeated |
| `--transcriptomics FILE` | Expression matrix TSV |
| `--epigenomics FILE` | Methylation file |
| `--chronological-age YEARS` | Compared with the epigenetic age |
| `--reference FILE` | Reference FASTA: 96-channel signatures, MSI, HRD microhomology |
| `--atac FILE` | ATAC-seq narrowPeak |
| `--cnv FILE` | VCF with CN field |
| `--fastq FILE` | FASTQ for QC |
| `--scrna DIR` | 10x MEX directory for single-cell analysis |
| `--bam FILE` | BAM for gene quantification |
| `--gtf FILE` | GTF/GFF3 annotation |
| `--strandedness KIND` | Library type for `--bam`: `unstranded` (default), `forward` or `reverse` |
| `--gmt FILE` | Gene sets for enrichment and GSEA, besides the built-in ones |

### Proteomics

| Flag | Default | Description |
|---|---|---|
| `--proteomics FILE…` | — | One or more mzML files |
| `--proteomics-dir DIR` | — | Directory of mzML files |
| `--fasta FILE` | — | Protein database FASTA |
| `--proteomics-fdr N` | `0.01` | FDR threshold (0.01 = 1%) |
| `--phospho-max-sites N` | `0` | Max phospho sites per peptide; 0 disables phosphoproteomics |

### Somatic variant calling

| Flag | Default | Description |
|---|---|---|
| `--tumor-bam FILE` | — | Tumor BAM (requires `--normal-bam`) |
| `--normal-bam FILE` | — | Matched normal BAM |
| `--somatic-min-lod N` | `6.3` | Minimum log-odds score for PASS calls |

### TMB and cancer biomarkers

| Flag | Default | Description |
|---|---|---|
| `--tmb-genome-mb N` | auto | Effective genome size in Mb for TMB. Taken from `--regions` if given, else detected: WGS ≈ 2800, WES ≈ 35. |

### Differential expression

| Flag | Description |
|---|---|
| `--raw-counts` | The matrix holds raw counts: DESeq2-style test |
| `--control-samples A,B` | Control columns (default: first half) |
| `--case-samples C,D` | Case columns (default: second half) |

### Comparison mode (tumor vs. normal / treatment vs. control)

Each needs the matching primary input.

| Flag | Description |
|---|---|
| `--compare-genomics FILE` | Control VCF |
| `--compare-transcriptomics FILE` | Control expression TSV |
| `--compare-epigenomics FILE` | Control methylation BED |
| `--compare-atac FILE` | Control ATAC narrowPeak |

### Single-cell options

| Flag | Default | Description |
|---|---|---|
| `--leiden-resolution N` | `1.0` | Higher values give more clusters |
| `--umap-neighbors N` | `15` | Number of UMAP neighbours |
| `--remove-doublets` | off | Leave predicted doublets out of the clustering |
| `--doublet-rate N` | 0.008 per 1000 cells | Expected fraction of doublets |
| `--no-umap` | off | Skip UMAP embedding (clustering still runs) |

### Output and performance

| Flag | Default | Description |
|---|---|---|
| `--output DIR` | `./multiomics_out` | Output directory (created if absent) |
| `--threads N` | all cores | Worker thread count |
| `--json` | off | JSON output only — no TUI, no HTML |
| `--no-tui` | off | Plain log output (automatic without a terminal) |
| `--no-ml` | off | Skip cross-modality correlation and joint factors |
| `--no-gpu` | off | Disable GPU acceleration; use CPU for UMAP |

### Skip flags — disable individual modules

| Flag | What it skips |
|---|---|
| `--skip-genomics` | Variant analysis |
| `--skip-transcriptomics` | Expression analysis |
| `--skip-epigenomics` | Methylation analysis |
| `--skip-proteomics` | Proteomics database search |
| `--skip-scrna` | Single-cell analysis |

### Presets and configuration

| Flag | Description |
|---|---|
| `--preset NAME` | Load a predefined threshold set |
| `--list-presets` | Print all available presets and exit |
| `--config FILE` | TOML configuration file |
| `--dump-config` | Print the default configuration as TOML and exit |

---

## Skip flags in practice

```bash
# Provide VCF but skip genomics (run only transcriptomics + epigenomics)
multiomics \
  --genomics mutations.vcf \
  --transcriptomics rna.tsv \
  --epigenomics wgbs.bed \
  --skip-genomics

# Full pipeline but skip the proteomics database search
multiomics \
  --genomics tumor.vcf \
  --transcriptomics rna.tsv \
  --epigenomics wgbs.bed \
  --proteomics mass_spec.mzML \
  --fasta proteome.fasta \
  --skip-proteomics

# Single-cell without UMAP (clustering still runs)
multiomics --scrna mex/ --no-umap

# Force CPU UMAP even when GPU is available
multiomics --scrna mex/ --no-gpu

# Skip cross-modality correlation and joint factors
multiomics \
  --genomics sample.vcf \
  --transcriptomics rna.tsv \
  --epigenomics wgbs.bed \
  --no-ml
```

---

## Presets

Presets adjust analysis thresholds for common study types without editing a config file.

| Preset | Use case |
|---|---|
| `cancer` | Somatic mutation analysis; lower Ti/Tv warning threshold |
| `plant` | Plant genome; adjusted GC and methylation norms |
| `rna-seq` | Expression-focused; DE-centric insights |
| `wgbs` | Whole-genome bisulfite; strict CpG island parameters |
| `atac` | Chromatin accessibility; ATAC signal thresholds |
| `clinical` | Clinical WGS; conservative QUAL and FDR cutoffs |

```bash
multiomics --genomics tumor.vcf --preset cancer --output ./results
multiomics --list-presets
```

---

## Configuration file

The full set of thresholds and performance knobs can be saved and edited as TOML:

```bash
multiomics --dump-config > my_config.toml
# edit my_config.toml to taste
multiomics --config my_config.toml --genomics sample.vcf ...
```

---

## GPU acceleration details

When compiled with `--features gpu`, UMAP uses a WebGPU compute shader for the k-NN step.

**Algorithm — GPU k-selection**: one GPU thread per cell. Each thread keeps a private max-heap of size k (max 64), scans every other cell, and writes only n×k indices and n×k distances. No n×n distance matrix is ever allocated or transferred.

- Readback size: n × k × 8 bytes — about **12 MB for 100 000 cells at k=15**
- Falls back to CPU automatically when n < 5 000 or no GPU adapter is found

**Platforms**: Vulkan (Linux, Windows), Metal (macOS / Apple Silicon), DX12 (Windows). No CUDA dependency.

**Benchmark on RTX 4050 (6 GB VRAM), version 0.1.0**:

| Cells | CPU | GPU (k-selection) |
|---|---|---|
| 2 000 | ~730 ms | CPU fallback |
| 5 000 | ~1.8 s | ~1.6 s |
| 10 000 | ~7 s | ~5 s |
| 20 000 | ~30 s | ~18 s |
| 50 000 | ~200 s | ~90 s |

---

## Feature flags at build time

| Cargo feature | What it adds |
|---|---|
| _(none / default)_ | Genomics, transcriptomics, epigenomics, ATAC-seq, CNV |
| `gpu` | GPU-accelerated UMAP (wgpu / Vulkan / Metal / DX12) |
| `longread` | Library function that reads methylation tags of PacBio / Nanopore BAM files; the command-line tool takes `modkit pileup` output instead |
| `full` | ATAC + CNV + longread |
| `full,gpu` | Everything |

---

## Scientific references

| Feature | Reference |
|---|---|
| Differential expression | Love et al. 2014 (Genome Biology); Welch 1947 |
| GSEA | Subramanian et al. 2005 (PNAS); Korotkevich et al. 2021 (fgsea, bioRxiv) |
| Joint factors | Argelaguet et al. 2018, 2020 (MOFA, MOFA+) |
| Horvath clock | Horvath 2013 (Genome Biology 14:R115); coefficients from its Additional file 3 |
| CpG islands | Gardiner-Garden & Frommer 1987 |
| Mutational signatures | Alexandrov et al. 2020 (Nature); COSMIC v3.3 |
| TMB | Chalmers et al. 2017 (Genome Medicine) |
| MSI | Huang et al. 2015 (MSIseq, Scientific Reports) |
| Kataegis | Alexandrov et al. 2013 (Nature) |
| Somatic calling | Cibulskis et al. 2013 (MuTect, Nature Biotechnology) |
| Polygenic scores | Lambert et al. 2021 (PGS Catalog, Nature Genetics) |
| Single-cell size factors | Lun et al. 2016 (scran, Genome Biology) |
| Doublets | Wolock et al. 2019 (Scrublet, Cell Systems); Germain et al. 2021 (scDblFinder, F1000Research) |
| Moderated t-test | Smyth 2004 (limma, Statistical Applications in Genetics and Molecular Biology) |
| Leiden clustering | Traag et al. 2019 (Scientific Reports) |
| UMAP | McInnes et al. 2018 (arXiv:1802.03426) |
| Read counting | Anders et al. 2015 (HTSeq, Bioinformatics) |

---

## Python, browser and workflows

| Directory | What it is |
|---|---|
| [`multiomics_py`](multiomics_py) | Python package: `pip install maturin && cd multiomics_py && maturin develop --release` |
| [`wasm`](wasm) | The browser version, built from the same source |
| [`multiqc_multiomics`](multiqc_multiomics) | MultiQC plugin: `pip install ./multiqc_multiomics` |
| [`workflows`](workflows) | Nextflow and Snakemake workflows |
| [`galaxy`](galaxy) | Galaxy tool wrapper |

---

## Development

```bash
# Verify all crates compile
cargo check --workspace

# Lint — zero warnings policy
cargo clippy --workspace -- -D warnings

# Tests
cargo test --workspace

# UMAP benchmarks (CPU vs GPU)
cd scrna_core
cargo bench                    # CPU only
cargo bench --features gpu     # CPU + GPU comparison
```

---

## License

Apache-2.0 — see [LICENSE](LICENSE).
