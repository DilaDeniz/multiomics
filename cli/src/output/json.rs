//! `multiqc_multiomics.json` and the tab-separated tables beside it.

use std::io::{BufWriter, Write};
use std::path::Path;

use anyhow::{Context, Result};
use epigenomics_core::Dmr;
use genomics_core::SomaticCall;
use proteomics_core::types::Psm;
use scrna_core::SingleCellSummary;
use serde_json::{json, Map, Value};
use transcriptomics_core::{significant_de, DiffExprResult, GeneCounts, GeneInterval};

use crate::config::Config;
use crate::context_detect::SampleContext;
use crate::results::Results;
use crate::runner::de_thresholds;

pub const JSON_FILE: &str = "multiqc_multiomics.json";

/// Write the MultiQC-compatible report. Sections of modules that did not run
/// are absent.
pub fn write_json(r: &Results, cfg: &Config, ctx: &SampleContext, output_dir: &Path) -> Result<()> {
    let path = output_dir.join(JSON_FILE);
    let file = std::fs::File::create(&path).with_context(|| format!("Cannot create '{}'", path.display()))?;
    let mut out = BufWriter::new(file);
    serde_json::to_writer_pretty(&mut out, &build_json(r, cfg, ctx)?)?;
    out.flush().with_context(|| format!("Cannot write '{}'", path.display()))?;
    log::info!("JSON report written to '{}'", path.display());
    Ok(())
}

fn build_json(r: &Results, cfg: &Config, ctx: &SampleContext) -> Result<Value> {
    let mut general = Map::new();
    let mut root = Map::new();

    if let Some(g) = &r.genomics {
        for (k, v) in [
            ("total_variants", json!(g.total_variants)),
            ("snp_count", json!(g.snp_count)),
            ("indel_count", json!(g.indel_count)),
            ("titv_ratio", json!(g.titv_ratio)),
        ] {
            general.insert(k.into(), v);
        }
        let section = json!({
            "sample": g.sample,
            "total_variants": g.total_variants,
            "filtered_out": g.n_filtered,
            "non_variant_records": g.n_non_variant,
            "off_target": g.n_off_target,
            "target_bp": g.target_bp,
            "sample_qc": g.sample_qc,
            "snp_count": g.snp_count,
            "indel_count": g.indel_count,
            "titv_ratio": g.titv_ratio,
            "high_impact_count": g.n_high_impact,
            "high_impact_genes": g.high_impact_genes,
            "unique_positions": g.unique_positions,
            "af_histogram": g.af_histogram,
            "per_chrom": g.per_chrom,
            "tumor_purity": r.integration.tumor_purity,
            "kataegis_loci": g.kataegis_loci,
            "hrd": g.hrd,
            "loh_chromosomes": g.loh_chromosomes,
            "tmb": g.tmb,
            "msi": g.msi,
            "cosmic_signatures": g.cosmic_signatures,
            "prs_scores": g.prs_scores,
        });
        root.insert("multiomics_genomics".into(), section);
    }
    if let Some(t) = &r.transcriptomics {
        general.insert("total_genes".into(), json!(t.total_genes));
        general.insert("expressed_genes".into(), json!(t.expressed_genes));
        let significant = t.diff_expr.as_deref().map(|de| significant_de(de, &de_thresholds(cfg)).len());
        let section = json!({
            "total_genes": t.total_genes,
            "expressed_genes": t.expressed_genes,
            "sample_count": t.sample_count,
            "sample_names": t.sample_names,
            "top_expressed": t.top_100_expressed,
            "diff_expr_method": t.de_method,
            "diff_expr_groups": t.de_groups.as_ref().map(|g| json!({"control": g[0], "case": g[1]})),
            "diff_expr_tested": t.diff_expr.as_ref().map(Vec::len),
            "diff_expr_count": significant,
        });
        root.insert("multiomics_transcriptomics".into(), section);
    }
    if let Some(e) = &r.epigenomics {
        general.insert("total_sites".into(), json!(e.total_sites));
        general.insert("global_methylation_pct".into(), json!(e.global_methylation_pct));
        general.insert("cpg_islands_detected".into(), json!(e.cpg_islands.len()));
        let per_chrom: Map<String, Value> =
            e.per_chrom.iter().map(|(c, m)| (c.clone(), json!(m.mean_methylation))).collect();
        let section = json!({
            "total_sites": e.total_sites,
            "global_methylation_pct": e.global_methylation_pct,
            "cpg_islands_detected": e.cpg_islands.len(),
            "hypermethylated_regions": e.hypermethylated.len(),
            "hypomethylated_regions": e.hypomethylated.len(),
            "per_chrom_methylation": per_chrom,
            "methylation_age": e.methylation_age,
        });
        root.insert("multiomics_epigenomics".into(), section);
    }

    // Purity, TMB, MSI and age are already in the sections above.
    let mut integration = serde_json::to_value(&r.integration)?;
    if let Some(o) = integration.as_object_mut() {
        for k in ["tumor_purity", "methylation_age", "tmb", "msi"] {
            o.remove(k);
        }
    }
    root.insert("multiomics_integration".into(), integration);

    let mut module = |name: &str, value: Result<Value, serde_json::Error>| -> Result<()> {
        let value = value?;
        if !value.is_null() {
            root.insert(format!("multiomics_{name}"), value);
        }
        Ok(())
    };
    #[cfg(feature = "atac")]
    module("atac", serde_json::to_value(&r.atac))?;
    module("cnv", serde_json::to_value(&r.cnv))?;
    module("somatic", serde_json::to_value(&r.somatic))?;
    module("quantification", serde_json::to_value(&r.quant))?;
    module("fastq", serde_json::to_value(&r.fastq))?;
    module("scrna", serde_json::to_value(&r.scrna))?;
    module("comparison", serde_json::to_value(&r.comparison))?;
    // The spectrum matches go to their own table.
    let mut proteomics = serde_json::to_value(&r.proteomics)?;
    if let Some(o) = proteomics.as_object_mut() {
        o.remove("psms");
    }
    module("proteomics", Ok(proteomics))?;

    if cfg.output.include_raw_data {
        let raw = json!({
            "high_impact_variants": r.genomics.as_ref().map(|g| &g.high_impact),
            "gene_variant_counts": r.genomics.as_ref().map(|g| &g.gene_variant_counts),
            "gene_expression": r.transcriptomics.as_ref().map(|t| &t.gene_stats),
            "gene_methylation": r.epigenomics.as_ref().map(|e| &e.gene_methylation),
            "cpg_islands": r.epigenomics.as_ref().map(|e| &e.cpg_islands),
            "hypermethylated": r.epigenomics.as_ref().map(|e| &e.hypermethylated),
            "hypomethylated": r.epigenomics.as_ref().map(|e| &e.hypomethylated),
        });
        root.insert("raw_data".into(), raw);
    }

    let headers = json!({
        "total_variants": {"title": "Variants", "format": "{:.0}", "scale": "Blues"},
        "titv_ratio": {"title": "Ti/Tv", "format": "{:.2}", "scale": "RdYlGn"},
        "expressed_genes": {"title": "Expressed Genes", "format": "{:.0}", "scale": "Greens"},
        "global_methylation_pct": {"title": "Global Meth %", "format": "{:.1}", "scale": "Oranges"},
    });
    root.insert("report_general_stats_data".into(), json!([{ "multiomics": general }]));
    root.insert("report_general_stats_headers".into(), headers);
    let metadata = json!({
        "tool": "multiomics",
        "version": env!("CARGO_PKG_VERSION"),
        "generated_at": jiff::Timestamp::now().to_string(),
        "threads_used": r.threads,
        "elapsed_seconds": r.elapsed_secs,
        "sample_context": ctx,
        "failures": r.failures,
    });
    root.insert("metadata".into(), metadata);
    Ok(Value::Object(root))
}

fn write_table(dir: &Path, name: &str, write: impl FnOnce(&mut dyn Write) -> std::io::Result<()>) -> Result<()> {
    let path = dir.join(name);
    let run = || {
        let mut out = BufWriter::new(std::fs::File::create(&path)?);
        write(&mut out)?;
        out.flush()
    };
    run().with_context(|| format!("Cannot write '{}'", path.display()))?;
    log::info!("Wrote '{}'", path.display());
    Ok(())
}

/// `gene_counts.tsv`: fragments per gene.
pub fn write_gene_counts(genes: &[GeneInterval], counts: &GeneCounts, dir: &Path) -> Result<()> {
    write_table(dir, "gene_counts.tsv", |out| {
        writeln!(out, "gene_id\tgene_name\tcount")?;
        for g in genes {
            let n = counts.counts.get(&g.gene_id).copied().unwrap_or(0);
            writeln!(out, "{}\t{}\t{n}", g.gene_id, g.gene_name.as_deref().unwrap_or(""))?;
        }
        Ok(())
    })
}

/// `differential_expression.tsv`: every tested gene.
pub fn write_diff_expr(de: &[DiffExprResult], dir: &Path) -> Result<()> {
    let na = |v: f64| if v.is_finite() { format!("{v:.6e}") } else { "NA".into() };
    write_table(dir, "differential_expression.tsv", |out| {
        writeln!(out, "gene_id\tmean_control\tmean_case\tlog2_fold_change\tp_value\tpadj")?;
        for d in de {
            writeln!(
                out,
                "{}\t{:.4}\t{:.4}\t{:.4}\t{}\t{}",
                d.gene_id,
                d.mean_s1,
                d.mean_s2,
                d.log2_fold_change,
                na(d.p_value),
                na(d.padj)
            )?;
        }
        Ok(())
    })
}

/// `dmrs.tsv`: differentially methylated regions, 0-based and half-open as in BED.
pub fn write_dmrs(dmrs: &[Dmr], dir: &Path) -> Result<()> {
    write_table(dir, "dmrs.tsv", |out| {
        writeln!(out, "chrom\tstart\tend\tn_sites\tcase_mean\tcontrol_mean\tdelta\tpadj\tgenes")?;
        for d in dmrs {
            writeln!(
                out,
                "{}\t{}\t{}\t{}\t{:.2}\t{:.2}\t{:.2}\t{:.6e}\t{}",
                d.chrom,
                d.start,
                d.end,
                d.n_sites,
                d.case_mean,
                d.control_mean,
                d.delta,
                d.padj,
                d.genes.join(",")
            )?;
        }
        Ok(())
    })
}

/// `single_cells.tsv`: cluster, UMAP position and doublet score of every cell.
/// Removed doublets have no cluster.
pub fn write_cells(s: &SingleCellSummary, dir: &Path) -> Result<()> {
    write_table(dir, "single_cells.tsv", |out| {
        let umap = if s.umap.is_some() { "\tumap_1\tumap_2" } else { "" };
        let doublets = if s.doublet_calls.is_some() { "\tdoublet_score\tdoublet" } else { "" };
        writeln!(out, "barcode\tcluster{umap}{doublets}")?;
        for (i, (barcode, cluster)) in s.barcodes.iter().zip(&s.clusters).enumerate() {
            write!(out, "{barcode}\t{cluster}")?;
            if let Some(u) = &s.umap {
                write!(out, "\t{:.4}\t{:.4}", u[i][0], u[i][1])?;
            }
            if let Some(d) = &s.doublet_calls {
                write!(out, "\t{:.4}\t{}", d[i].0, d[i].1)?;
            }
            writeln!(out)?;
        }
        for (barcode, score) in &s.removed_doublets {
            let umap = if s.umap.is_some() { "\tNA\tNA" } else { "" };
            writeln!(out, "{barcode}\tNA{umap}\t{score:.4}\ttrue")?;
        }
        Ok(())
    })
}

/// `psms.tsv`: the best peptide-spectrum matches.
pub fn write_psms(psms: &[Psm], dir: &Path) -> Result<()> {
    write_table(dir, "psms.tsv", |out| {
        writeln!(out, "scan\tpeptide\tprotein\tcharge\thyperscore\tmass_error_ppm\tq_value")?;
        for p in psms {
            writeln!(
                out,
                "{}\t{}\t{}\t{}\t{:.3}\t{:.3}\t{:.5}",
                p.scan, p.peptide, p.protein, p.charge, p.hyperscore, p.mass_error_ppm, p.q_value
            )?;
        }
        Ok(())
    })
}

/// `somatic.vcf`: calls that pass all filters.
pub fn write_somatic_vcf(calls: &[SomaticCall], dir: &Path) -> Result<()> {
    write_table(dir, "somatic.vcf", |out| {
        writeln!(out, "##fileformat=VCFv4.3")?;
        writeln!(out, "##source=multiomics-{}", env!("CARGO_PKG_VERSION"))?;
        writeln!(out, "##FILTER=<ID=PASS,Description=\"All filters passed\">")?;
        writeln!(out, "##INFO=<ID=SOMATIC,Number=0,Type=Flag,Description=\"Somatic call\">")?;
        writeln!(out, "##INFO=<ID=TLOD,Number=1,Type=Float,Description=\"Somatic log-odds score\">")?;
        writeln!(out, "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">")?;
        writeln!(out, "##FORMAT=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">")?;
        writeln!(out, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNORMAL\tTUMOR")?;
        for c in calls.iter().filter(|c| c.pass) {
            writeln!(
                out,
                "{}\t{}\t.\t{}\t{}\t.\tPASS\tSOMATIC;TLOD={:.2}\tDP:AF\t{}:{:.4}\t{}:{:.4}",
                c.chrom,
                c.pos + 1, // pileup positions are 0-based
                c.ref_base as char,
                c.alt_base as char,
                c.lod_score,
                c.normal_depth,
                c.normal_af,
                c.tumor_depth,
                c.tumor_af
            )?;
        }
        Ok(())
    })
}
