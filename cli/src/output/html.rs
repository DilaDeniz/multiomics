//! Self-contained HTML report. Sections of analyses that did not run are left out.

use std::path::Path;

use anyhow::{Context, Result};
use genomics_core::GenomicsSummary;
use integration_layer::{EnrichmentResult, GeneParadox, GeneState, InsightLevel, IntegrationSummary, ParadoxKind};
use transcriptomics_core::{significant_de, TranscriptomicsSummary};

use super::circos::circos;
use super::svg::{columns, compact, esc, heatmap, ranked, sbs96, scatter, series, thousands, Point, Scatter};
use super::{by_chrom, modules};
use crate::config::{ColorScheme, Config};
use crate::context_detect::SampleContext;
use crate::results::Results;
use crate::runner::de_thresholds;

/// Volcano points drawn per group; more only make the page heavy.
const MAX_VOLCANO_POINTS: usize = 3000;

const STYLE: &str = include_str!("report.css");

pub fn write_html_report(r: &Results, cfg: &Config, ctx: &SampleContext, output_dir: &Path) -> Result<()> {
    let path = output_dir.join("report.html");
    std::fs::write(&path, render(r, cfg, ctx)).with_context(|| format!("Cannot write '{}'", path.display()))?;
    log::info!("HTML report written to '{}'", path.display());
    Ok(())
}

fn render(r: &Results, cfg: &Config, ctx: &SampleContext) -> String {
    let theme = match cfg.output.color_scheme {
        ColorScheme::Auto => "auto",
        ColorScheme::Dark => "dark",
        ColorScheme::Light => "light",
    };
    let mut body = String::new();
    for f in &r.failures {
        body += &note("crit", "Failed", f);
    }
    body += &summary_cards(r, cfg);
    body += &insights(&r.integration);
    body += &context_notes(ctx);
    if let Some(svg) = circos_for(r, ctx) {
        body += &section("Genome overview", &svg);
    }
    if let Some(g) = &r.genomics {
        body += &genomics(g);
        body += &cancer(g, &r.integration);
        body += &prs(g);
    }
    if let Some(t) = &r.transcriptomics {
        body += &transcriptomics(t, cfg);
    }
    if let Some(e) = &r.epigenomics {
        let data: Vec<_> =
            by_chrom(&e.per_chrom).into_iter().map(|(c, m)| (c.to_string(), m.mean_methylation)).collect();
        body += &section(
            "Mean methylation by chromosome",
            &columns("Mean methylation by chromosome", &data, "%", Some(100.0)),
        );
        body += &clock(e);
    }
    body += &integration(&r.integration);
    body += &modules::sections(r);

    let nav = contents(&body);
    format!(
        "<!DOCTYPE html>\n<html lang=\"en\" data-theme=\"{theme}\">\n<head>\n<meta charset=\"UTF-8\">\n\
         <meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n<title>{title}</title>\n\
         <style>\n{STYLE}</style>\n</head>\n<body>\n<div class=\"page\">\n<header><h1>{title}</h1>{facts}</header>\n\
         <div class=\"body\">\n<nav aria-label=\"Sections\">{nav}</nav>\n<main>\n{body}</main>\n</div>\n\
         <footer>For research use only; not a diagnostic device. Made with \
         <a href=\"https://github.com/DilaDeniz/multiomics\">multiomics</a> {version} in {secs:.1} s on \
         {threads} threads.</footer>\n</div>\n</body>\n</html>\n",
        title = esc(&cfg.output.report_title),
        facts = facts(r, ctx),
        version = env!("CARGO_PKG_VERSION"),
        secs = r.elapsed_secs,
        threads = r.threads,
    )
}

fn circos_for(r: &Results, ctx: &SampleContext) -> Option<String> {
    use crate::context_detect::DetectedSpecies::{Mouse, Plant};
    if matches!(ctx.species, Mouse | Plant) {
        return None;
    }
    circos(r.genomics.as_ref(), r.epigenomics.as_ref())
}

// ── Building blocks; values are HTML, so text must go through `esc` ──────────

pub fn section(title: &str, body: &str) -> String {
    let words: Vec<String> = title
        .split(|c: char| !c.is_ascii_alphanumeric())
        .filter(|w| !w.is_empty())
        .map(str::to_ascii_lowercase)
        .collect();
    format!("<section id=\"{}\"><h2>{}</h2>\n{body}\n</section>\n", words.join("-"), esc(title))
}

/// Links to the sections of `body`, as written by [`section`].
fn contents(body: &str) -> String {
    body.split("<section id=\"")
        .skip(1)
        .filter_map(|s| {
            let (id, rest) = s.split_once("\"><h2>")?;
            let (title, _) = rest.split_once("</h2>")?;
            Some(format!("<a href=\"#{id}\">{title}</a>"))
        })
        .collect()
}

pub fn card(title: &str, stats: &[(&str, String)]) -> String {
    let rows: String =
        stats.iter().map(|(k, v)| format!("<div><dt>{}</dt><dd>{v}</dd></div>", esc(k))).collect();
    format!("<div class=\"card\"><h3>{}</h3><dl>{rows}</dl></div>", esc(title))
}

pub fn cards(cards: &[String]) -> String {
    format!("<div class=\"cards\">{}</div>\n", cards.concat())
}

/// `level` is one of "good", "warn", "crit" and "info".
pub fn badge(level: &str, text: &str) -> String {
    format!("<span class=\"badge {level}\">{}</span>", esc(text))
}

pub fn note(level: &str, tag: &str, text: &str) -> String {
    format!("<p class=\"note {level}\"><b>{}</b> {}</p>\n", esc(tag), esc(text))
}

/// Table whose number columns are right-aligned; the first column names the row.
pub fn table(headers: &[&str], rows: &[Vec<String>]) -> String {
    let is_number = |c: &str| {
        let c = c.trim_start_matches("<b>");
        c.starts_with(|c: char| c.is_ascii_digit() || "+-−".contains(c)) && c.chars().count() <= 24
    };
    let class = |i: usize| {
        let mut filled = rows.iter().filter_map(|r| r.get(i)).filter(|c| !c.is_empty() && *c != "n/a").peekable();
        if i > 0 && filled.peek().is_some() && filled.all(|c| is_number(c)) { " class=\"n\"" } else { "" }
    };
    let classes: Vec<&str> = (0..headers.len()).map(class).collect();
    let head: String = headers.iter().zip(&classes).map(|(h, k)| format!("<th{k}>{}</th>", esc(h))).collect();
    let body: String = rows
        .iter()
        .map(|r| {
            let cells: String = r.iter().zip(&classes).map(|(c, k)| format!("<td{k}>{c}</td>")).collect();
            format!("<tr>{cells}</tr>\n")
        })
        .collect();
    format!("<div class=\"scroll\"><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>\n")
}

pub fn p_value(p: f64) -> String {
    match p {
        p if !p.is_finite() => "n/a".into(),
        p if p >= 0.001 => format!("{p:.3}"),
        p => format!("{p:.1e}"),
    }
}

fn opt(v: Option<f64>, f: impl Fn(f64) -> String) -> String {
    v.map_or_else(|| "n/a".into(), f)
}

fn percent(v: f64) -> String {
    format!("{:.1}%", v * 100.0)
}

// ── Overview ─────────────────────────────────────────────────────────────────

fn summary_cards(r: &Results, cfg: &Config) -> String {
    let mut out = Vec::new();
    if let Some(g) = &r.genomics {
        let c = &cfg.genomics;
        let titv = format!("{:.2}", g.titv_ratio);
        let titv = match g.titv_ratio {
            0.0 => "n/a".into(),
            t if t < c.titv_warn_below || t > c.titv_warn_above => badge("warn", &titv),
            _ => badge("good", &titv),
        };
        let mut stats = vec![
            ("Variants", thousands(g.total_variants)),
            ("SNVs", thousands(g.snp_count)),
            ("Indels", thousands(g.indel_count)),
            ("Ti/Tv", titv),
            ("High impact", thousands(g.n_high_impact)),
        ];
        if g.n_filtered > 0 {
            stats.push(("Failed FILTER (left out)", thousands(g.n_filtered)));
        }
        if g.target_bp.is_some() {
            stats.push(("Outside the target regions (left out)", thousands(g.n_off_target)));
        }
        out.push(card("Genomics", &stats));
        if let Some(q) = g.sample_qc.as_ref().filter(|q| q.het_snvs + q.hom_snvs + q.x_sites > 0) {
            let mut stats = vec![
                ("Heterozygous SNVs", thousands(q.het_snvs)),
                ("Homozygous SNVs", thousands(q.hom_snvs)),
                ("Heterozygous / homozygous", opt(q.het_hom_ratio, |r| format!("{r:.2}"))),
                ("Insertions / deletions", format!("{} / {}", thousands(q.insertions), thousands(q.deletions))),
            ];
            if let (Some(s), Some(f)) = (q.sex_chromosomes, q.x_het_fraction) {
                stats.push(("Sex chromosomes", format!("{} ({} of chrX heterozygous)", s.as_str(), percent(f))));
            }
            out.push(card("Genotypes", &stats));
        }
    }
    if let Some(t) = &r.transcriptomics {
        let share = t.expressed_genes as f64 / t.total_genes.max(1) as f64;
        let mut stats = vec![
            ("Genes", thousands(t.total_genes)),
            (
                "Expressed",
                format!("{} ({})", thousands(t.expressed_genes), percent(share)),
            ),
            ("Samples", t.sample_count.to_string()),
        ];
        if let Some(de) = &t.diff_expr {
            let n = significant_de(de, &de_thresholds(cfg)).len();
            stats.push(("Differentially expressed", thousands(n as u64)));
        }
        out.push(card("Transcriptomics", &stats));
    }
    if let Some(e) = &r.epigenomics {
        let meth = format!("{:.1}%", e.global_methylation_pct);
        let meth = match e.global_methylation_pct {
            m if m < cfg.epigenomics.global_meth_crit_below => badge("crit", &meth),
            m if m < cfg.epigenomics.global_meth_warn_below => badge("warn", &meth),
            _ => badge("good", &meth),
        };
        let stats = [
            ("CpG sites", thousands(e.total_sites)),
            ("Global methylation", meth),
            ("CpG islands", thousands(e.cpg_islands.len() as u64)),
            ("Hypermethylated regions", thousands(e.hypermethylated.len() as u64)),
            ("Hypomethylated regions", thousands(e.hypomethylated.len() as u64)),
        ];
        out.push(card("Epigenomics", &stats));
    }
    if out.is_empty() {
        String::new()
    } else {
        section("Overview", &cards(&out))
    }
}

/// What is known about the sample, for the head of the page.
fn facts(r: &Results, ctx: &SampleContext) -> String {
    let mut facts = Vec::new();
    if let Some(s) = r.genomics.as_ref().and_then(|g| g.sample.as_ref()) {
        facts.push(("Sample", esc(s)));
    }
    if r.genomics.is_some() || r.transcriptomics.is_some() || r.epigenomics.is_some() {
        facts.push(("Species", esc(ctx.species.as_str())));
    }
    if let Some(b) = &ctx.genome_build {
        facts.push(("Genome build", esc(b)));
    }
    if let Some(a) = ctx.genomics_assay {
        facts.push(("Variant assay", esc(a.as_str())));
    }
    if let Some(a) = ctx.epigenomics_assay {
        facts.push(("Methylation assay", esc(a.as_str())));
    }
    facts.push(("Created", jiff::Timestamp::now().strftime("%Y-%m-%d %H:%M UTC").to_string()));
    let items: String = facts.iter().map(|(k, v)| format!("<div><dt>{k}</dt><dd>{v}</dd></div>")).collect();
    format!("<dl class=\"facts\">{items}</dl>")
}

fn context_notes(ctx: &SampleContext) -> String {
    let mut out: String = ctx.warnings.iter().map(|w| note("warn", "Warning", w)).collect();
    if let Some(p) = &ctx.suggested_preset {
        out += &note("info", "Preset", &format!("--preset {} may fit better: {}.", p.preset, p.reason));
    }
    if out.is_empty() {
        out
    } else {
        section("About the input", &out)
    }
}

fn insights(i: &IntegrationSummary) -> String {
    if i.insights.is_empty() {
        return String::new();
    }
    let body: String = i
        .insights
        .iter()
        .map(|i| match i.level {
            InsightLevel::Info => note("info", "Info", &i.message),
            InsightLevel::Warning => note("warn", "Warning", &i.message),
            InsightLevel::Critical => note("crit", "Critical", &i.message),
        })
        .collect();
    section("Findings", &body)
}

// ── Genomics ─────────────────────────────────────────────────────────────────

fn genomics(g: &GenomicsSummary) -> String {
    let data: Vec<_> = by_chrom(&g.per_chrom).into_iter().map(|(c, d)| (c.to_string(), d.total as f64)).collect();
    let mut out = section("Variants by chromosome", &columns("Variants by chromosome", &data, "", None));
    let n = g.af_histogram.len();
    if g.af_histogram.iter().any(|c| *c > 0) {
        let data: Vec<_> = g
            .af_histogram
            .iter()
            .enumerate()
            .map(|(i, c)| {
                let edge = |i: usize| i as f64 / n as f64;
                (format!("{:.2}–{:.2}", edge(i), edge(i + 1)), *c as f64)
            })
            .collect();
        out += &section("Allele frequencies", &columns("Variants by allele frequency", &data, "", None));
    }
    out
}

fn cancer(g: &GenomicsSummary, i: &IntegrationSummary) -> String {
    let mut top = Vec::new();
    let mut notes = String::new();
    if let Some(t) = &g.tmb {
        let level = if t.tmb_class == "TMB-H" { "warn" } else { "info" };
        let stats = [
            ("Burden", format!("{:.2} per Mb", t.tmb)),
            ("Class", badge(level, &t.tmb_class)),
            ("Genome size", format!("{:.0} Mb, {}", t.genome_mb, esc(&t.genome_mb_source))),
        ];
        top.push(card("Tumor mutational burden", &stats));
        if t.tmb_class == "TMB-H" {
            let text = "High means at least 10 mutations per Mb. Clinical use needs an approved test.";
            notes += &note("info", "TMB", text);
        }
        notes += &t.note.as_deref().map_or(String::new(), |n| note("info", "TMB", n));
    }
    if let Some(m) = &g.msi {
        let level = if m.msi_class == "MSI-H" { "warn" } else { "info" };
        let mut stats = vec![("Class", badge(level, &m.msi_class)), ("Indels", thousands(m.total_indels))];
        match m.repeat_indels_per_mb {
            Some(r) => stats.push(("Indels in repeats", format!("{r:.3} per Mb"))),
            None => stats.push(("Homopolymer indels", percent(m.homopolymer_indel_frac))),
        }
        stats.push(("Method", esc(&m.method)));
        top.push(card("Microsatellite instability", &stats));
        notes += &m.note.as_deref().map_or(String::new(), |n| note("info", "MSI", n));
    }
    if let Some(h) = &g.hrd {
        let level = match h.hrd_class.as_str() {
            "HRD-HIGH" => "crit",
            "HRD-INTERMEDIATE" => "warn",
            _ => "info",
        };
        let mut stats = vec![
            ("Class", badge(level, &h.hrd_class)),
            ("Indel score", format!("{:.3}", h.hrd_indel_score)),
            ("Indels", thousands(h.total_indels)),
            ("Deletions of 1 bp", percent(h.del_1bp_frac)),
            ("Deletions of 2–5 bp", percent(h.del_2_5bp_frac)),
            ("Deletions of 6–50 bp", percent(h.del_6_50bp_frac)),
        ];
        if h.reference_used {
            stats.push(("Deletions with microhomology", percent(h.del_with_mh_frac)));
        }
        top.push(card("Homologous recombination", &stats));
        notes += &h.note.as_deref().map_or(String::new(), |n| note("info", "HRD", n));
    }
    if let Some(p) = &i.tumor_purity {
        let stats = [
            ("Consensus", opt(p.consensus_purity, percent)),
            ("From allele frequencies", opt(p.vaf_purity, percent)),
            ("From methylation", opt(p.methylation_purity, percent)),
            ("Class", badge("info", &p.purity_class)),
        ];
        top.push(card("Tumor purity", &stats));
        if p.discordant {
            notes += &note("warn", "Purity", "The two estimates disagree: heterogeneity or a technical artifact.");
        }
    }
    let mut out = String::new();
    if !top.is_empty() {
        out += &section("Cancer biomarkers", &(cards(&top) + &notes));
    }

    if !g.kataegis_loci.is_empty() {
        let rows: Vec<_> = g
            .kataegis_loci
            .iter()
            .take(50)
            .map(|k| {
                vec![
                    format!("{}:{}–{}", esc(&k.chrom), thousands(k.start), thousands(k.end)),
                    k.n_mutations.to_string(),
                    format!("{:.0} bp", k.geometric_mean_imd),
                    esc(&k.dominant_change),
                ]
            })
            .collect();
        out += &section(
            "Kataegis",
            &table(&["Locus", "Mutations", "Mean distance", "Dominant change"], &rows),
        );
    }
    let loh: Vec<_> = g
        .loh_chromosomes
        .iter()
        .filter(|l| l.loh_flagged)
        .map(|l| {
            vec![
                esc(&l.chrom),
                l.n_het_variants.to_string(),
                format!("{:.3}", l.median_af_deviation),
                percent(l.skewed_fraction),
            ]
        })
        .collect();
    if !loh.is_empty() {
        let headers = ["Chromosome", "Heterozygous variants", "Median AF deviation", "Skewed"];
        out += &section("Loss of heterozygosity", &table(&headers, &loh));
    }

    if let Some(s) = g.cosmic_signatures.as_ref().filter(|s| s.spectrum_6ch.total_snvs > 0) {
        let mut body = format!("<p>{}</p>", esc(&s.summary));
        match &s.sbs96 {
            Some(s96) => {
                body += &sbs96(&s96.fractions);
                let fit = opt(s.reconstruction_cosine, |c| format!("{c:.3}"));
                body += &format!(
                    "<p class=\"dim\">{} SNVs with known context, {} without. Cosine similarity of the fit: {fit}.</p>",
                    thousands(s96.total),
                    thousands(s96.skipped_no_context)
                );
            }
            None => {
                let names = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"];
                let data: Vec<_> =
                    names.iter().zip(s.spectrum_6ch.fractions).map(|(n, f)| (n.to_string(), f * 100.0)).collect();
                body += &columns("Substitution types", &data, "%", None);
            }
        }
        if !s.dominant_signatures.is_empty() {
            let rows: Vec<_> = s
                .dominant_signatures
                .iter()
                .map(|m| vec![esc(&m.signature), format!("{:.3}", m.weight), esc(&m.etiology)])
                .collect();
            body += &table(&["Signature", "Weight", "Etiology"], &rows);
        }
        body += &s.note.as_deref().map_or(String::new(), |n| note("info", "Note", n));
        out += &section("Mutational signatures", &(body + &format!("<p class=\"dim\">{}</p>", esc(&s.method))));
    }
    out
}

fn prs(g: &GenomicsSummary) -> String {
    if g.prs_scores.is_empty() {
        return String::new();
    }
    let rows: Vec<_> = g
        .prs_scores
        .iter()
        .map(|p| {
            vec![
                esc(&p.pgs_id),
                esc(&p.trait_reported),
                format!("{:.4}", p.raw_score),
                format!("{} of {} ({})", p.variants_scored, p.variants_total, percent(p.coverage)),
                esc(p.note.as_deref().unwrap_or("")),
            ]
        })
        .collect();
    let explain = "<p class=\"dim\">Raw sums of effect weights. A risk percentile needs a reference \
                   population with the same ancestry, scored the same way.</p>";
    section(
        "Polygenic scores",
        &(table(&["Score", "Trait", "Raw score", "Variants scored", "Note"], &rows) + explain),
    )
}

// ── Transcriptomics ──────────────────────────────────────────────────────────

fn transcriptomics(t: &TranscriptomicsSummary, cfg: &Config) -> String {
    let top: Vec<_> = t.top_100_expressed.iter().take(20).cloned().collect();
    let mut out = String::new();
    if !top.is_empty() {
        out += &section("Highest expression", &ranked("Highest mean expression", &top, ""));
    }
    out += &volcano(t, cfg);
    if let Some(pca) = &t.sample_pca {
        let group = |label: &String| {
            let groups = t.de_groups.as_ref();
            groups.and_then(|g| g.iter().position(|names| names.contains(label)))
        };
        let points: Vec<Point> = pca
            .points
            .iter()
            .zip(&pca.labels)
            .map(|(p, l)| Point { x: p[0], y: p[1], series: group(l).unwrap_or(0), title: l.clone() })
            .collect();
        let few = points.len() <= 12;
        let axis = |i: usize| {
            let share = pca.explained_variance_ratio.get(i).copied().unwrap_or(0.0);
            format!("PC{} ({})", i + 1, percent(share))
        };
        let opts = Scatter {
            name: "Principal components of the samples",
            x_label: &axis(0),
            y_label: &axis(1),
            radius: 5.0,
            labels: Vec::new(),
            ..Default::default()
        };
        let mut body = scatter(&opts, &points);
        if t.de_groups.is_some() {
            body += &key(&["Control", "Case"]);
        }
        if few {
            let rows: Vec<_> = points
                .iter()
                .map(|p| vec![esc(&p.title), format!("{:.2}", p.x), format!("{:.2}", p.y)])
                .collect();
            body += &table(&["Sample", "PC1", "PC2"], &rows);
        }
        out += &section("Samples", &body);
    }
    out
}

fn key(names: &[&str]) -> String {
    let items: String = names
        .iter()
        .enumerate()
        .map(|(i, n)| format!("<i style=\"background:{}\"></i>{} ", series(i), esc(n)))
        .collect();
    format!("<p class=\"key\">{items}</p>")
}

fn volcano(t: &TranscriptomicsSummary, cfg: &Config) -> String {
    let Some(de) = t.diff_expr.as_deref().filter(|d| !d.is_empty()) else {
        return String::new();
    };
    let cut = de_thresholds(cfg);
    let significant = significant_de(de, &cut);
    let chosen: std::collections::HashSet<&str> = significant.iter().map(|d| d.gene_id.as_str()).collect();
    // p-values that underflow to 0 are drawn at the top.
    let floor = de.iter().map(|d| d.padj).filter(|p| *p > 0.0).fold(1.0, f64::min);
    let point = |d: &transcriptomics_core::DiffExprResult, series| Point {
        x: d.log2_fold_change,
        y: -d.padj.max(floor).log10(),
        series,
        title: format!("{}: log2FC {:.2}, padj {}", d.gene_id, d.log2_fold_change, p_value(d.padj)),
    };
    let rest: Vec<_> = de.iter().filter(|d| d.padj.is_finite() && !chosen.contains(d.gene_id.as_str())).collect();
    let step = rest.len().div_ceil(MAX_VOLCANO_POINTS).max(1);
    let mut points: Vec<Point> = rest.iter().step_by(step).map(|d| point(d, usize::MAX)).collect();
    points.extend(
        significant.iter().take(MAX_VOLCANO_POINTS).map(|d| point(d, usize::from(d.log2_fold_change > 0.0))),
    );

    let method = t.de_method.as_deref().unwrap_or("Unknown method");
    let groups = t.de_groups.as_ref().map_or(String::new(), |g| {
        format!("{} against {}. ", esc(&g[1].join(", ")), esc(&g[0].join(", ")))
    });
    let mut body = format!(
        "<p class=\"dim\">{groups}{}. Dashed lines: padj {}, |log2FC| {}.</p>",
        esc(method),
        cut.padj,
        cut.log2fc
    );
    if points.is_empty() {
        body += &note("info", "Note", "No adjusted p-values: the design has no replicates to estimate variation.");
    } else {
        let opts = Scatter {
            name: "Volcano plot",
            x_label: "log2 fold change",
            y_label: "−log10 adjusted p",
            radius: 3.0,
            x_lines: vec![-cut.log2fc, cut.log2fc],
            y_lines: vec![-cut.padj.log10()],
            ..Default::default()
        };
        body += &scatter(&opts, &points);
        body += &key(&["Down in case", "Up in case"]);
    }
    let mut ranked: Vec<_> = significant;
    ranked.sort_by(|a, b| a.padj.total_cmp(&b.padj).then(a.gene_id.cmp(&b.gene_id)));
    let rows: Vec<_> = ranked
        .iter()
        .take(25)
        .map(|d| {
            vec![
                esc(&d.gene_id),
                format!("{:+.2}", d.log2_fold_change),
                compact(d.mean_s1),
                compact(d.mean_s2),
                p_value(d.padj),
            ]
        })
        .collect();
    if !rows.is_empty() {
        body += &table(&["Gene", "log2FC", "Mean control", "Mean case", "padj"], &rows);
    }
    section("Differential expression", &body)
}

// ── Epigenomics ──────────────────────────────────────────────────────────────

fn clock(e: &epigenomics_core::EpigenomicsSummary) -> String {
    let Some(m) = &e.methylation_age else {
        return String::new();
    };
    let level = match m.confidence.as_str() {
        "HIGH" => "good",
        "MODERATE" => "warn",
        _ => "crit",
    };
    let mut stats = vec![
        ("Methylation age", format!("<b class=\"hero\">{:.1}</b> years", m.biological_age)),
        ("Clock CpGs measured", format!("{} of {} ({})", m.cpgs_found, m.cpgs_total, percent(m.coverage))),
        ("Confidence", badge(level, &m.confidence)),
    ];
    if let Some(d) = m.age_delta {
        stats.push(("Difference to chronological age", format!("{d:+.1} years")));
    }
    let text = format!(
        "<p class=\"dim\">Horvath's 353-CpG clock (2013, Genome Biology 14:R115), {} coordinates. \
         Unmeasured CpGs take the median of the training data.</p>",
        esc(&m.genome_build)
    );
    section("Epigenetic clock", &(cards(&[card("Horvath 2013", &stats)]) + &text))
}

// ── Integration ──────────────────────────────────────────────────────────────

fn integration(i: &IntegrationSummary) -> String {
    let mut out = String::new();
    if !i.correlations.is_empty() {
        let labels = ["Genomics", "Transcriptomics", "Epigenomics"];
        let rows: Vec<_> = i
            .correlations
            .iter()
            .map(|c| {
                vec![
                    format!("{} × {}", esc(&c.modality_a), esc(&c.modality_b)),
                    esc(&c.measure),
                    format!("{:.3}", c.rho),
                    p_value(c.p_value),
                    thousands(c.n_genes as u64),
                ]
            })
            .collect();
        let body = heatmap("Correlation between modalities", &i.correlation_matrix, &labels)
            + &table(&["Pair", "Measured across genes", "Spearman ρ", "p", "Genes"], &rows);
        out += &section("Correlation between modalities", &body);
    }
    if let Some(m) = &i.mofa {
        let n = m.views.first().map_or(0, |v| v.r2_per_factor.len());
        let mut headers = vec!["Factor"];
        headers.extend(m.views.iter().map(|v| v.name.as_str()));
        headers.push("Top genes");
        let rows: Vec<_> = (0..n)
            .map(|k| {
                let genes: Vec<&str> =
                    m.top_genes.get(k).into_iter().flatten().take(6).map(|g| g.0.as_str()).collect();
                let r2 = m.views.iter().map(|v| percent(v.r2_per_factor[k]));
                [(k + 1).to_string()].into_iter().chain(r2).chain([esc(&genes.join(", "))]).collect()
            })
            .collect();
        let text = format!(
            "<p class=\"dim\">Variance explained per modality by factors shared across {} genes.</p>",
            thousands(m.n_genes as u64)
        );
        out += &section("Joint factors", &(text + &table(&headers, &rows)));
    }
    out += &pathways("Enriched pathways", &i.top_pathways);
    out += &pathways("Enriched GMT gene sets", &i.custom_pathways);
    if !i.gsea.is_empty() {
        let mut sets: Vec<_> = i.gsea.iter().collect();
        sets.sort_by(|a, b| a.padj.total_cmp(&b.padj).then(b.nes.abs().total_cmp(&a.nes.abs())));
        let rows: Vec<_> = sets
            .iter()
            .take(25)
            .map(|g| {
                vec![
                    esc(&g.pathway_name),
                    format!("{:+.2}", g.nes),
                    p_value(g.p_value),
                    p_value(g.padj),
                    g.n_genes_pathway.to_string(),
                    esc(&g.leading_edge.iter().take(6).cloned().collect::<Vec<_>>().join(", ")),
                ]
            })
            .collect();
        out += &section(
            "Gene set enrichment analysis",
            &table(&["Gene set", "NES", "p", "padj", "Genes", "Leading edge"], &rows),
        );
    }
    out += &immune(i);
    out += &gene_states(i);
    out += &paradoxes(&i.paradoxes);
    out
}

fn pathways(title: &str, list: &[EnrichmentResult]) -> String {
    if list.is_empty() {
        return String::new();
    }
    let rows: Vec<_> = list
        .iter()
        .map(|r| {
            let padj = p_value(r.padj);
            vec![
                esc(&r.pathway_id),
                esc(&r.pathway_name),
                format!("{} of {}", r.overlap, r.pathway_size),
                p_value(r.p_value),
                if r.padj < 0.05 { format!("<b>{padj}</b>") } else { padj },
            ]
        })
        .collect();
    section(title, &table(&["Set", "Name", "Overlap", "p (Fisher)", "padj"], &rows))
}

fn immune(i: &IntegrationSummary) -> String {
    let Some(e) = &i.immune_evasion else {
        return String::new();
    };
    let level = match e.evasion_class.as_str() {
        "HIGH" => "crit",
        "MODERATE" => "warn",
        _ => "good",
    };
    let stats = [
        ("Score", format!("{:.2}", e.immune_evasion_score)),
        ("Class", badge(level, &e.evasion_class)),
        ("Checkpoint expression", format!("{:.2}", e.checkpoint_score)),
        ("Antigen presentation", format!("{:.2}", e.antigen_presentation_score)),
        ("B2M", opt(e.b2m_tpm, |v| format!("{v:.1}"))),
    ];
    let genes: Vec<_> = e.detected_genes.iter().map(|(g, v)| vec![esc(g), format!("{v:.2}")]).collect();
    let mut body = cards(&[card("Immune evasion", &stats)]);
    body += &e.note.as_deref().map_or(String::new(), |n| note("info", "Note", n));
    body += &table(&["Checkpoint gene", "Mean expression"], &genes);
    body += "<p class=\"dim\">0.6 × checkpoint expression + 0.4 × (1 − antigen presentation). \
             A heuristic without clinical validation.</p>";
    section("Immune evasion", &body)
}

fn gene_states(i: &IntegrationSummary) -> String {
    let known: Vec<_> = i.gene_states.iter().filter(|g| g.state != GeneState::Unknown).take(100).collect();
    if known.is_empty() {
        return String::new();
    }
    let counts: Vec<String> = i.gene_state_counts.iter().map(|(s, n)| format!("{} {n}", esc(s))).collect();
    let rows: Vec<_> = known
        .iter()
        .map(|g| {
            vec![
                esc(&g.gene),
                format!("<span class=\"dot\" style=\"background:{}\"></span>{}", g.state.html_color(), g.state.as_str()),
                opt(g.mean_tpm, |v| format!("{v:.1}")),
                opt(g.mean_methylation, |v| format!("{v:.0}%")),
                opt(g.log2_fold_change, |v| format!("{v:+.2}")),
                esc(&g.description),
            ]
        })
        .collect();
    let body = format!("<p class=\"dim\">All genes: {}. The table shows up to 100.</p>", counts.join(" · "))
        + &table(&["Gene", "State", "Expression", "Methylation", "log2FC", "Meaning"], &rows);
    section("Gene regulatory states", &body)
}

fn paradoxes(list: &[GeneParadox]) -> String {
    if list.is_empty() {
        return String::new();
    }
    let rows: Vec<_> = list
        .iter()
        .take(100)
        .map(|p| {
            let kind = match &p.kind {
                ParadoxKind::MultiHit { n_modalities } => format!("Hit in {n_modalities} modalities"),
                ParadoxKind::MethylatedButExpressed => "Methylated but expressed".into(),
                ParadoxKind::VariantInActiveGene => "Variant in an active gene".into(),
                ParadoxKind::VariantInSilentGene => "Variant in a silent gene".into(),
                ParadoxKind::DifferentialWithoutVariant => "Differential without a variant".into(),
                ParadoxKind::VariantWithoutExpression => "Variant without differential expression".into(),
            };
            let e = &p.evidence;
            let evidence: Vec<String> = [
                e.mean_tpm.map(|v| format!("expression {v:.1}")),
                e.mean_methylation.map(|v| format!("methylation {v:.0}%")),
                e.max_variant_qual.map(|v| format!("QUAL {v:.0}")),
                e.log2_fold_change.map(|v| format!("log2FC {v:+.2}")),
                e.padj.filter(|p| p.is_finite()).map(|v| format!("padj {}", p_value(v))),
            ]
            .into_iter()
            .flatten()
            .collect();
            vec![esc(&p.gene), kind, evidence.join(", "), esc(&p.summary)]
        })
        .collect();
    section("Conflicting signals", &table(&["Gene", "Signal", "Evidence", "Interpretation"], &rows))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::context_detect::detect_sample_context;

    fn page(r: &Results, cfg: &Config) -> String {
        render(r, cfg, &detect_sample_context(None, None, None, None))
    }

    #[test]
    fn only_analysed_modalities_appear() {
        let mut g = GenomicsSummary { total_variants: 1234, ..Default::default() };
        g.per_chrom.insert("chr1".into(), Default::default());
        let html = page(&Results { genomics: Some(g), ..Default::default() }, &Config::default());
        assert!(html.contains("<h3>Genomics</h3>") && html.contains("1,234"));
        assert!(!html.contains("<h3>Transcriptomics</h3>") && !html.contains("<h3>Epigenomics</h3>"));
    }

    #[test]
    fn title_theme_and_failures_are_used_and_escaped() {
        let mut cfg = Config::default();
        cfg.output.report_title = "A <b> & c".into();
        cfg.output.color_scheme = ColorScheme::Light;
        let r = Results { failures: vec!["<script>".into()], ..Default::default() };
        let html = page(&r, &cfg);
        assert!(html.contains("<h1>A &lt;b&gt; &amp; c</h1>") && html.contains("data-theme=\"light\""));
        assert!(!html.contains("<script>"));
    }

    #[test]
    fn contents_link_to_every_section() {
        let body = section("A & b: c", "x") + &section("Second", "");
        assert_eq!(contents(&body), "<a href=\"#a-b-c\">A &amp; b: c</a><a href=\"#second\">Second</a>");
        assert!(body.contains("id=\"a-b-c\""));
    }

    #[test]
    fn only_number_columns_are_right_aligned() {
        let row = |a: &str, b: &str, c: &str| [a, b, c].map(String::from).to_vec();
        let html = table(&["1", "n", "text"], &[row("1", "-0.5", "x"), row("2", "n/a", "3 mm")]);
        assert!(html.contains("<th>1</th><th class=\"n\">n</th><th>text</th>"), "{html}");
    }
}
