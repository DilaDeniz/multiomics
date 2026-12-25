//! Report sections of the optional modules.

use epigenomics_core::DmrSummary;
use genomics_core::{CnvRecord, CnvSummary, FastqSummary};
use proteomics_core::ProteomicsSummary;
use scrna_core::SingleCellSummary;
use transcriptomics_core::QuantSummary;

use super::by_chrom;
use super::html::{card, cards, note, p_value, section, table};
use super::svg::{columns, compact, esc, ranked, scatter, thousands, Point, Scatter};
use crate::compare::ComparisonSummary;
use crate::results::{Results, SomaticReport};

/// Cells drawn in the UMAP plot; more only make the page heavy.
const MAX_CELLS: usize = 10_000;

pub fn sections(r: &Results) -> String {
    let mut out = String::new();
    if let Some(c) = &r.comparison {
        out += &comparison(c);
    }
    if let Some(s) = &r.somatic {
        out += &somatic(s);
    }
    if let Some(c) = &r.cnv {
        out += &cnv(c);
    }
    #[cfg(feature = "atac")]
    if let Some(a) = &r.atac {
        out += &atac(a);
    }
    if let Some(s) = &r.scrna {
        out += &scrna(s);
    }
    if let Some(p) = &r.proteomics {
        out += &proteomics(p);
    }
    if let Some(q) = &r.quant {
        out += &quant(q);
    }
    if let Some(f) = &r.fastq {
        out += &fastq(f);
    }
    out
}

fn comparison(c: &ComparisonSummary) -> String {
    let (case, control) = (esc(&c.case_label), esc(&c.control_label));
    let mut rows = Vec::new();
    let mut row = |name: &str, a: String, b: String| rows.push(vec![name.to_string(), a, b]);
    if let Some(g) = &c.genomics {
        row("Variants", thousands(g.case_total_variants), thousands(g.control_total_variants));
        row("Variants only here", thousands(g.case_only_variants), thousands(g.control_only_variants));
        row("Ti/Tv", format!("{:.2}", g.case_titv), format!("{:.2}", g.control_titv));
    }
    if let Some(t) = &c.transcriptomics {
        row("Expressed genes", thousands(t.case_expressed_genes), thousands(t.control_expressed_genes));
        row("Expressed only here", thousands(t.n_gained), thousands(t.n_lost));
    }
    if let Some(e) = &c.epigenomics {
        let pct = |v: f64| format!("{v:.1}%");
        row("Global methylation", pct(e.case_global_meth), pct(e.control_global_meth));
        row("CpG islands", e.case_cpg_islands.to_string(), e.control_cpg_islands.to_string());
    }
    if let Some(a) = &c.atac {
        row("ATAC-seq peaks", thousands(a.case_peaks), thousands(a.control_peaks));
        row("Open chromatin (bp)", thousands(a.case_open_bp), thousands(a.control_open_bp));
    }
    if let Some(d) = c.epigenomics.as_ref().and_then(|e| e.dmrs.as_ref()) {
        row("Regions with more methylation", thousands(d.n_hyper), thousands(d.n_hypo));
    }
    let mut body = table(&["", &c.case_label, &c.control_label], &rows);
    body += &c.insights.iter().map(|i| note("info", "Finding", i)).collect::<String>();
    if let Some(d) = c.epigenomics.as_ref().and_then(|e| e.dmrs.as_ref()) {
        body += &dmrs(d, c);
    }
    let mut list = |title: String, genes: &[String]| {
        if !genes.is_empty() {
            let names: Vec<String> = genes.iter().take(60).map(|g| esc(g)).collect();
            body += &format!("<h3>{title}</h3><p class=\"dim\">{}</p>", names.join(", "));
        }
    };
    if let Some(g) = &c.genomics {
        list(format!("Genes with variants only in {case}"), &g.case_only_genes);
    }
    if let Some(t) = &c.transcriptomics {
        list(format!("Expressed in {case}, not in {control}"), &t.gained_genes);
        list(format!("Expressed in {control}, not in {case}"), &t.lost_genes);
    }
    section(&format!("{} against {}", c.case_label, c.control_label), &body)
}

fn dmrs(d: &DmrSummary, c: &ComparisonSummary) -> String {
    let mut out = String::from("<h3>Differentially methylated regions</h3>");
    let tested = format!(
        "{} windows tested, {} cytosines measured in both samples.",
        thousands(d.tested_windows),
        thousands(d.shared_sites)
    );
    if d.regions.is_empty() {
        return out + &format!("<p class=\"dim\">None found. {tested}</p>");
    }
    let rows: Vec<_> = d
        .regions
        .iter()
        .take(25)
        .map(|r| {
            vec![
                format!("{}:{}–{}", esc(&r.chrom), thousands(r.start + 1), thousands(r.end)),
                r.n_sites.to_string(),
                format!("{:.0}%", r.case_mean),
                format!("{:.0}%", r.control_mean),
                format!("{:+.0}", r.delta),
                p_value(r.padj),
                esc(&r.genes.join(", ")),
            ]
        })
        .collect();
    let mut headers = vec!["Region", "Sites", c.case_label.as_str(), c.control_label.as_str(), "Difference", "padj"];
    let named = d.regions.iter().take(25).any(|r| !r.genes.is_empty());
    let rows = if named {
        headers.push("Genes");
        rows
    } else {
        rows.into_iter().map(|r| r[..6].to_vec()).collect()
    };
    out += &table(&headers, &rows);
    out + &format!(
        "<p class=\"dim\">{tested} The p-values describe how consistent a change is along the region, not \
         how it varies between individuals. All regions are in dmrs.tsv.</p>"
    )
}

fn somatic(s: &SomaticReport) -> String {
    let m = &s.summary;
    let stats = [
        ("Calls that pass", thousands(m.pass_count)),
        ("Filtered candidates", thousands(m.filtered_count)),
        ("Mean allele frequency", format!("{:.1}%", m.mean_tumor_af * 100.0)),
        ("Ti/Tv", if m.titv_ratio > 0.0 { format!("{:.2}", m.titv_ratio) } else { "n/a".into() }),
    ];
    let mut body = cards(&[card("Tumor against normal", &stats)]);
    if m.pass_count > 0 {
        let data: Vec<_> = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"]
            .map(|k| (k.to_string(), m.mutation_spectrum.get(k).copied().unwrap_or(0) as f64))
            .to_vec();
        body += &columns("Substitution types", &data, "", None);
        let rows: Vec<_> = s
            .calls
            .iter()
            .take(50)
            .map(|c| {
                vec![
                    format!("{}:{}", esc(&c.chrom), thousands(c.pos + 1)),
                    format!("{}→{}", c.ref_base as char, c.alt_base as char),
                    format!("{:.1}% of {}", c.tumor_af * 100.0, c.tumor_depth),
                    format!("{:.1}% of {}", c.normal_af * 100.0, c.normal_depth),
                    format!("{:.1}", c.lod_score),
                ]
            })
            .collect();
        body += &table(&["Position", "Change", "Tumor reads", "Normal reads", "LOD"], &rows);
    }
    section("Somatic variants", &(body + "<p class=\"dim\">All passing calls are in somatic.vcf.</p>"))
}

fn cnv(c: &CnvSummary) -> String {
    let altered = match c.genome_bp {
        Some(_) => "Genome altered",
        None => "Altered part of the segments",
    };
    let stats = [
        ("Segments", thousands(c.total_segments)),
        ("Mean ploidy", format!("{:.2}", c.estimated_ploidy)),
        (altered, format!("{:.1}%", c.fraction_genome_altered * 100.0)),
        ("Homozygous deletions", thousands(c.homdel_count)),
        ("Heterozygous deletions", thousands(c.hetdel_count)),
        ("Gains", thousands(c.lowamp_count)),
        ("High amplifications", thousands(c.highamp_count)),
    ];
    let data: Vec<_> =
        by_chrom(&c.per_chrom).into_iter().map(|(k, s)| (k.to_string(), s.mean_copy_number)).collect();
    let mut body = cards(&[card("Copy number", &stats)]);
    body += &columns("Mean copy number by chromosome", &data, "", None);
    let row = |r: &CnvRecord| {
        vec![
            esc(r.gene.as_deref().unwrap_or("")),
            r.class.as_str().to_string(),
            format!("{}:{}–{}", esc(&r.chrom), thousands(r.start), thousands(r.end)),
            format!("{:.1}", r.copy_number),
        ]
    };
    let rows: Vec<_> = c.driver_amplifications.iter().chain(&c.driver_deletions).take(50).map(row).collect();
    if !rows.is_empty() {
        body += "<h3>Strong changes</h3>";
        body += &table(&["Gene", "Class", "Segment", "Copies"], &rows);
    }
    section("Copy-number variation", &body)
}

#[cfg(feature = "atac")]
fn atac(a: &atacseq_core::AtacSummary) -> String {
    let stats = [
        ("Peaks", thousands(a.total_peaks)),
        ("Open chromatin", format!("{} bp", compact(a.total_open_chromatin_bp as f64))),
        ("Mean width", format!("{:.0} bp", a.mean_peak_width)),
        ("Median signal", format!("{:.2}", a.median_signal_value)),
        ("Narrower than 500 bp", format!("{:.1}%", a.fraction_narrow_peaks * 100.0)),
    ];
    let data: Vec<_> =
        by_chrom(&a.per_chrom).into_iter().map(|(k, s)| (k.to_string(), s.total_peaks as f64)).collect();
    let rows: Vec<_> = a
        .top_peaks
        .iter()
        .take(15)
        .map(|p| {
            vec![
                format!("{}:{}–{}", esc(&p.chrom), thousands(p.start), thousands(p.end)),
                esc(&p.name),
                format!("{:.2}", p.signal_value),
                if p.q_value_log10 >= 0.0 { format!("{:.1}", p.q_value_log10) } else { "n/a".into() },
            ]
        })
        .collect();
    let body = cards(&[card("ATAC-seq", &stats)])
        + &columns("Peaks by chromosome", &data, "", None)
        + &table(&["Strongest peaks", "Name", "Signal", "−log10 q"], &rows);
    section("Open chromatin", &body)
}

fn scrna(s: &SingleCellSummary) -> String {
    let mut stats = vec![
        ("Cells", format!("{} of {} pass QC", thousands(s.n_cells_after_qc as u64), thousands(s.n_cells_raw as u64))),
        ("Median genes per cell", format!("{:.0}", s.median_genes_per_cell)),
        ("Median counts per cell", format!("{:.0}", s.median_counts_per_cell)),
        ("Variable genes used", thousands(s.n_hvg as u64)),
        ("Clusters", s.n_clusters.to_string()),
    ];
    let mut notes = String::new();
    if let Some(d) = &s.doublets {
        if d.threshold.is_some() {
            let share = d.n_doublets as f64 / s.n_cells_after_qc.max(1) as f64 * 100.0;
            let what = if d.removed { "Doublets removed" } else { "Predicted doublets" };
            stats.push((what, format!("{} ({share:.1}%)", thousands(d.n_doublets as u64))));
            notes += &format!(
                "<p class=\"dim\">About {:.0}% of all doublets can be recognised; those of two cells of the \
                 same type cannot.</p>",
                d.detectable_fraction * 100.0
            );
        } else {
            notes += "<p class=\"dim\">Simulated doublets look like the cells themselves, so none were called.</p>";
        }
    }
    let mut body = cards(&[card("Single cells", &stats)]) + &notes;
    if let Some(umap) = &s.umap {
        let step = umap.len().div_ceil(MAX_CELLS).max(1);
        let points: Vec<Point> = umap
            .iter()
            .zip(&s.clusters)
            .step_by(step)
            .map(|(p, c)| Point {
                x: f64::from(p[0]),
                y: f64::from(p[1]),
                series: *c as usize,
                title: format!("Cluster {c}"),
            })
            .collect();
        // Colours repeat no meaning past eight clusters, so name each on the plot.
        let labels = (0..s.n_clusters)
            .filter_map(|c| {
                let own = points.iter().filter(|p| p.series == c as usize);
                let median = |f: fn(&Point) -> f64| {
                    let mut v: Vec<f64> = own.clone().map(f).collect();
                    v.sort_by(f64::total_cmp);
                    v.get(v.len() / 2).copied()
                };
                Some((median(|p| p.x)?, median(|p| p.y)?, c.to_string()))
            })
            .collect();
        let opts = Scatter {
            name: "UMAP of the cells",
            x_label: "UMAP 1",
            y_label: "UMAP 2",
            radius: if points.len() > 2000 { 1.5 } else { 3.0 },
            labels,
            hide_ticks: true,
            ..Default::default()
        };
        body += &scatter(&opts, &points);
    }
    let rows: Vec<_> = s
        .cluster_sizes
        .iter()
        .enumerate()
        .map(|(c, n)| {
            let genes: Vec<String> = s
                .top_markers
                .iter()
                .filter(|m| m.cluster as usize == c)
                .map(|m| format!("{} (log2FC {:.1}, AUC {:.2})", esc(&m.gene_id), m.log2_fold_change, m.auc))
                .collect();
            vec![c.to_string(), thousands(*n as u64), genes.join(", ")]
        })
        .collect();
    body += &table(&["Cluster", "Cells", "Markers"], &rows);
    section("Single-cell RNA-seq", &(body + "<p class=\"dim\">All cells are in single_cells.tsv.</p>"))
}

fn proteomics(p: &ProteomicsSummary) -> String {
    let stats = [
        ("MS2 spectra", thousands(p.n_ms2.into())),
        ("Matches (PSMs)", thousands(p.n_psms_1pct.into())),
        ("Peptides", thousands(p.n_peptides_1pct.into())),
        ("Proteins", thousands(p.n_proteins_1pct.into())),
        ("Median hyperscore", format!("{:.1}", p.median_hyperscore)),
    ];
    let mut body = cards(&[card("At the chosen FDR", &stats)]);
    let rows: Vec<_> = p
        .top_proteins
        .iter()
        .take(20)
        .map(|t| {
            vec![
                esc(&t.protein),
                t.n_psms.to_string(),
                t.n_unique_peptides.to_string(),
                format!("{:.1}", t.top_score),
                p_value(t.q_value),
            ]
        })
        .collect();
    body += &table(&["Protein", "PSMs", "Peptides", "Top score", "q"], &rows);
    section("Proteomics", &(body + "<p class=\"dim\">The matches are in psms.tsv.</p>"))
}

fn quant(q: &QuantSummary) -> String {
    let share = |n: u64| {
        format!("{} ({:.1}%)", thousands(n), n as f64 / q.total_reads.max(1) as f64 * 100.0)
    };
    let stats = [
        ("Fragments", thousands(q.total_reads)),
        ("Assigned to a gene", share(q.assigned_reads)),
        ("Ambiguous", share(q.ambiguous_reads)),
        ("Outside exons", share(q.no_feature_reads)),
        ("Genes detected", thousands(q.n_genes_detected)),
    ];
    let top: Vec<_> = q.top_genes.iter().map(|(g, n)| (g.clone(), *n as f64)).collect();
    let body = cards(&[card("Read counting", &stats)])
        + &ranked("Genes with the most fragments", &top, "")
        + "<p class=\"dim\">All genes are in gene_counts.tsv.</p>";
    section("Gene quantification", &body)
}

fn fastq(f: &FastqSummary) -> String {
    let stats = [
        ("Reads", thousands(f.total_reads)),
        ("Bases", compact(f.total_bases as f64)),
        ("Mean length", format!("{:.0} bp", f.mean_read_length)),
        ("GC", format!("{:.1}%", f.gc_content_pct)),
        ("Bases at Q30 or better", format!("{:.1}%", f.q30_pct)),
    ];
    section("Read quality", &cards(&[card("FASTQ", &stats)]))
}
