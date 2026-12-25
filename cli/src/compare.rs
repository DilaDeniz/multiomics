//! Tumor-vs-normal / treatment-vs-control comparison.
//!
//! Each control file is analysed with the settings of its case file and
//! compared modality by modality; any subset of modalities may be given.

use std::collections::HashSet;

use anyhow::Result;
use serde::{Deserialize, Serialize};

use biomics_core::normalize_chrom;
use epigenomics_core::{find_dmrs, parse_bed, DmrOptions, DmrSummary, EpigenomicsSummary, SiteMethylation};
use genomics_core::{genotype_concordance, DonorMatch, GenomicsSummary, GenotypeConcordance};
use transcriptomics_core::TranscriptomicsSummary;

use crate::args::Cli;
use crate::config::{CompareConfig, Config};
use crate::results::Results;
use crate::runner;

/// Genes listed per direction; the counts cover all of them.
const MAX_LISTED_GENES: usize = 500;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ChromVariantDelta {
    pub chrom: String,
    pub case_total: u64,
    pub control_total: u64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GenomicsComparison {
    pub case_total_variants: u64,
    pub control_total_variants: u64,
    /// case / control; absent when the control has no variants.
    pub variant_burden_ratio: Option<f64>,
    pub case_titv: f64,
    pub control_titv: f64,
    /// Alleles found in both files.
    pub shared_variants: u64,
    pub case_only_variants: u64,
    pub control_only_variants: u64,
    /// Genes with a high-confidence variant that the control lacks.
    pub case_only_genes: Vec<String>,
    pub per_chrom: Vec<ChromVariantDelta>,
    /// Whether both files come from one person. Absent without germline
    /// genotypes or with too few shared sites.
    pub genotypes: Option<GenotypeConcordance>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TranscriptomicsComparison {
    pub case_expressed_genes: u64,
    pub control_expressed_genes: u64,
    pub shared_expressed_genes: u64,
    pub n_gained: u64,
    pub n_lost: u64,
    /// Expressed in the case but not in the control, strongest first.
    pub gained_genes: Vec<String>,
    /// Expressed in the control but not in the case, strongest first.
    pub lost_genes: Vec<String>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ChromMethDelta {
    pub chrom: String,
    pub case_mean: f64,
    pub control_mean: f64,
    /// case − control
    pub delta: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EpigenomicsComparison {
    pub case_global_meth: f64,
    pub control_global_meth: f64,
    /// case − control, in percentage points.
    pub delta_global_meth: f64,
    pub case_cpg_islands: usize,
    pub control_cpg_islands: usize,
    /// Chromosomes present in both files, largest difference first.
    pub per_chrom: Vec<ChromMethDelta>,
    pub differentially_methylated_chroms: Vec<String>,
    /// Differentially methylated regions; the list itself is in `dmrs.tsv`.
    pub dmrs: Option<DmrSummary>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AtacComparison {
    pub case_peaks: u64,
    pub control_peaks: u64,
    pub case_open_bp: u64,
    pub control_open_bp: u64,
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct ComparisonSummary {
    pub case_label: String,
    pub control_label: String,
    pub genomics: Option<GenomicsComparison>,
    pub transcriptomics: Option<TranscriptomicsComparison>,
    pub epigenomics: Option<EpigenomicsComparison>,
    pub atac: Option<AtacComparison>,
    /// Plain-English findings.
    pub insights: Vec<String>,
}

/// Analyse the control files and compare them with the finished case analyses.
///
/// `case.genomics` must still hold its full variant list.
pub fn run_comparison(cli: &Cli, cfg: &Config, case: &Results) -> Result<ComparisonSummary> {
    let mut out = ComparisonSummary {
        case_label: cfg.compare.case_label.clone(),
        control_label: cfg.compare.control_label.clone(),
        ..Default::default()
    };
    if let (Some(case), Some(path)) = (&case.genomics, &cli.compare_genomics) {
        let mut opts = runner::genomics_options(cli, cfg)?;
        opts.vcf.sample = None; // names a column of the case file
        out.genomics = Some(diff_genomics(case, &genomics_core::analyze_vcf_with(path, &opts, None)?));
    }
    if let (Some(case), Some(path)) = (&case.transcriptomics, &cli.compare_transcriptomics) {
        let mut opts = runner::transcriptomics_options(cli, cfg);
        opts.groups = None;
        let control = transcriptomics_core::analyze_tsv_with(path, &opts, None)?;
        out.transcriptomics = Some(diff_transcriptomics(case, &control, opts.expressed_tpm));
    }
    if let (Some(case), Some(path), Some(case_path)) =
        (&case.epigenomics, &cli.compare_epigenomics, &cli.epigenomics)
    {
        // Only the compact form of one file is held while the other is read.
        let control = parse_bed(path)?;
        let summary = epigenomics_core::analyze_records(&control, &runner::epigenomics_options(cli, cfg), None)?;
        let control = SiteMethylation::from_records(&control);
        let sites = SiteMethylation::from_records(&parse_bed(case_path)?);
        let c = &cfg.compare;
        let opts = DmrOptions {
            window_bp: c.dmr_window_bp,
            min_sites: c.dmr_min_sites,
            min_delta: c.delta_meth_threshold,
            max_padj: c.dmr_max_padj,
        };
        let mut e = diff_epigenomics(case, &summary, c.delta_meth_threshold);
        e.dmrs = Some(find_dmrs(&sites, &control, &opts));
        out.epigenomics = Some(e);
    }
    #[cfg(feature = "atac")]
    if let (Some(case), Some(path)) = (&case.atac, &cli.compare_atac) {
        let control = atacseq_core::analyze_narrowpeak_with(path, &runner::atac_options(cfg), None)?;
        out.atac = Some(AtacComparison {
            case_peaks: case.total_peaks,
            control_peaks: control.total_peaks,
            case_open_bp: case.total_open_chromatin_bp,
            control_open_bp: control.total_open_chromatin_bp,
        });
    }
    out.insights = derive_insights(&out, &cfg.compare);
    Ok(out)
}

fn diff_genomics(case: &GenomicsSummary, control: &GenomicsSummary) -> GenomicsComparison {
    fn alleles(g: &GenomicsSummary) -> HashSet<(&str, u64, &str, &str)> {
        g.all_variants
            .iter()
            .map(|v| (normalize_chrom(&v.chrom), v.pos, v.ref_allele.as_str(), v.alt_allele.as_str()))
            .collect()
    }
    let (a, b) = (alleles(case), alleles(control));
    let shared = a.intersection(&b).count() as u64;

    let mut case_only_genes: Vec<String> = case
        .high_impact
        .iter()
        .filter(|v| {
            let key = (normalize_chrom(&v.chrom), v.pos, v.ref_allele.as_str(), v.alt_allele.as_str());
            !b.contains(&key)
        })
        .filter_map(|v| v.gene.clone())
        .collect();
    case_only_genes.sort_unstable();
    case_only_genes.dedup();
    case_only_genes.truncate(MAX_LISTED_GENES);

    let control_total = |chrom: &str| {
        let same = |k: &&String| normalize_chrom(k) == normalize_chrom(chrom);
        control.per_chrom.keys().find(same).map_or(0, |k| control.per_chrom[k].total)
    };
    let mut per_chrom: Vec<ChromVariantDelta> = case
        .per_chrom
        .iter()
        .map(|(chrom, d)| ChromVariantDelta {
            chrom: chrom.clone(),
            case_total: d.total,
            control_total: control_total(chrom),
        })
        .collect();
    let known: HashSet<&str> = case.per_chrom.keys().map(|c| normalize_chrom(c)).collect();
    per_chrom.extend(control.per_chrom.iter().filter(|(c, _)| !known.contains(normalize_chrom(c))).map(
        |(chrom, d)| ChromVariantDelta { chrom: chrom.clone(), case_total: 0, control_total: d.total },
    ));
    per_chrom.sort_by(|x, y| {
        let delta = |d: &ChromVariantDelta| d.case_total.abs_diff(d.control_total);
        delta(y).cmp(&delta(x)).then_with(|| x.chrom.cmp(&y.chrom))
    });

    GenomicsComparison {
        case_total_variants: case.total_variants,
        control_total_variants: control.total_variants,
        variant_burden_ratio: (control.total_variants > 0)
            .then(|| case.total_variants as f64 / control.total_variants as f64),
        case_titv: case.titv_ratio,
        control_titv: control.titv_ratio,
        shared_variants: shared,
        case_only_variants: a.len() as u64 - shared,
        control_only_variants: b.len() as u64 - shared,
        case_only_genes,
        per_chrom,
        genotypes: genotype_concordance(&case.all_variants, &control.all_variants),
    }
}

fn diff_transcriptomics(
    case: &TranscriptomicsSummary,
    control: &TranscriptomicsSummary,
    expressed: f64,
) -> TranscriptomicsComparison {
    // A gene missing from the other matrix was not measured, which is not the
    // same as not being expressed.
    let only = |x: &TranscriptomicsSummary, y: &TranscriptomicsSummary| {
        let mut genes: Vec<(&String, f64)> = x
            .gene_stats
            .iter()
            .filter(|(g, s)| s.mean >= expressed && y.gene_stats.get(*g).is_some_and(|o| o.mean < expressed))
            .map(|(g, s)| (g, s.mean))
            .collect();
        genes.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.cmp(b.0)));
        let n = genes.len() as u64;
        (n, genes.into_iter().take(MAX_LISTED_GENES).map(|(g, _)| g.clone()).collect())
    };
    let (n_gained, gained_genes) = only(case, control);
    let (n_lost, lost_genes) = only(control, case);
    let shared = case.gene_stats.iter().filter(|(g, s)| {
        s.mean >= expressed && control.gene_stats.get(*g).is_some_and(|o| o.mean >= expressed)
    });
    TranscriptomicsComparison {
        case_expressed_genes: case.expressed_genes,
        control_expressed_genes: control.expressed_genes,
        shared_expressed_genes: shared.count() as u64,
        n_gained,
        n_lost,
        gained_genes,
        lost_genes,
    }
}

fn diff_epigenomics(
    case: &EpigenomicsSummary,
    control: &EpigenomicsSummary,
    threshold: f64,
) -> EpigenomicsComparison {
    let mut per_chrom: Vec<ChromMethDelta> = case
        .per_chrom
        .iter()
        .filter_map(|(chrom, c)| {
            let same = |k: &&String| normalize_chrom(k) == normalize_chrom(chrom);
            let other = &control.per_chrom[control.per_chrom.keys().find(same)?];
            Some(ChromMethDelta {
                chrom: chrom.clone(),
                case_mean: c.mean_methylation,
                control_mean: other.mean_methylation,
                delta: c.mean_methylation - other.mean_methylation,
            })
        })
        .collect();
    per_chrom.sort_by(|a, b| {
        b.delta.abs().total_cmp(&a.delta.abs()).then_with(|| a.chrom.cmp(&b.chrom))
    });
    EpigenomicsComparison {
        case_global_meth: case.global_methylation_pct,
        control_global_meth: control.global_methylation_pct,
        delta_global_meth: case.global_methylation_pct - control.global_methylation_pct,
        case_cpg_islands: case.cpg_islands.len(),
        control_cpg_islands: control.cpg_islands.len(),
        differentially_methylated_chroms: per_chrom
            .iter()
            .filter(|d| d.delta.abs() >= threshold)
            .map(|d| d.chrom.clone())
            .collect(),
        per_chrom,
        dmrs: None,
    }
}

fn derive_insights(c: &ComparisonSummary, cfg: &CompareConfig) -> Vec<String> {
    let (case, control) = (&c.case_label, &c.control_label);
    let first = |names: &[String]| {
        let more = if names.len() > 3 { ", …" } else { "" };
        format!("{}{more}", names.iter().take(3).cloned().collect::<Vec<_>>().join(", "))
    };
    let mut out = Vec::new();

    if let Some(g) = &c.genomics {
        match g.variant_burden_ratio {
            Some(r) if r > cfg.variant_fc_threshold => out.push(format!(
                "{case} has {r:.1}× the variants of {control} ({} vs {}).",
                g.case_total_variants, g.control_total_variants
            )),
            Some(r) if r < 1.0 / cfg.variant_fc_threshold => {
                out.push(format!("{case} has fewer variants than {control} (ratio {r:.2})."))
            }
            _ => {}
        }
        if let Some(c) = &g.genotypes {
            let agree = format!("{:.1}% of the genotypes at {} shared sites agree", c.concordance * 100.0, c.shared_sites);
            out.push(match c.donors {
                DonorMatch::Same => format!("{case} and {control} come from the same person: {agree}."),
                DonorMatch::Different => format!(
                    "{case} and {control} come from different people: only {agree}. \
                     If they should be a matched pair, check for a sample swap."
                ),
                DonorMatch::Unclear => format!(
                    "It is unclear whether {case} and {control} come from the same person: {agree}. \
                     Relatives, contamination or loss of heterozygosity can cause this."
                ),
            });
        }
        if g.case_only_variants > 0 {
            let genes = match g.case_only_genes.as_slice() {
                [] => String::new(),
                genes => format!(", with high-confidence variants in {}", first(genes)),
            };
            out.push(format!("{} variants occur only in {case}{genes}.", g.case_only_variants));
        }
        if g.case_titv > 0.0 && g.control_titv > 0.0 && (g.case_titv - g.control_titv).abs() > 0.3 {
            out.push(format!(
                "Ti/Tv differs: {:.2} in {case}, {:.2} in {control}.",
                g.case_titv, g.control_titv
            ));
        }
    }
    if let Some(t) = &c.transcriptomics {
        if t.n_gained > 0 {
            out.push(format!("{} genes are expressed only in {case} ({}).", t.n_gained, first(&t.gained_genes)));
        }
        if t.n_lost > 0 {
            out.push(format!("{} genes are expressed only in {control} ({}).", t.n_lost, first(&t.lost_genes)));
        }
    }
    if let Some(e) = &c.epigenomics {
        if e.delta_global_meth.abs() >= cfg.delta_meth_threshold {
            out.push(format!(
                "Global methylation is {:.1}% in {case} and {:.1}% in {control} ({:+.1} points).",
                e.case_global_meth, e.control_global_meth, e.delta_global_meth
            ));
        }
        if !e.differentially_methylated_chroms.is_empty() {
            out.push(format!(
                "{} chromosomes differ by at least {:.0} points of methylation ({}).",
                e.differentially_methylated_chroms.len(),
                cfg.delta_meth_threshold,
                first(&e.differentially_methylated_chroms)
            ));
        }
        if let Some(d) = e.dmrs.as_ref().filter(|d| !d.regions.is_empty()) {
            let mut genes: Vec<String> = Vec::new();
            for g in d.regions.iter().flat_map(|r| &r.genes) {
                if !genes.contains(g) && genes.len() < 4 {
                    genes.push(g.clone());
                }
            }
            let genes = if genes.is_empty() { String::new() } else { format!(" (for example in {})", first(&genes)) };
            out.push(format!(
                "{} regions gain and {} lose methylation in {case}{genes}.",
                d.n_hyper, d.n_hypo
            ));
        }
    }
    if let Some(a) = &c.atac {
        out.push(format!(
            "{} open-chromatin peaks in {case}, {} in {control}.",
            a.case_peaks, a.control_peaks
        ));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use genomics_core::VariantRecord;
    use transcriptomics_core::GeneStats;

    #[test]
    fn variants_are_compared_by_allele() {
        let g = |list: &[(&str, u64, &str)]| GenomicsSummary {
            total_variants: list.len() as u64,
            all_variants: list
                .iter()
                .map(|(c, pos, alt)| VariantRecord {
                    chrom: c.to_string(),
                    pos: *pos,
                    ref_allele: "A".into(),
                    alt_allele: alt.to_string(),
                    ..Default::default()
                })
                .collect(),
            ..Default::default()
        };
        let d = diff_genomics(
            &g(&[("chr1", 5, "G"), ("chr1", 9, "T"), ("chr2", 5, "G")]),
            &g(&[("1", 5, "G"), ("1", 9, "C")]),
        );
        assert_eq!((d.shared_variants, d.case_only_variants, d.control_only_variants), (1, 2, 1));
        assert_eq!(d.variant_burden_ratio, Some(1.5));
        assert_eq!(diff_genomics(&g(&[("1", 5, "G")]), &g(&[])).variant_burden_ratio, None);
    }

    #[test]
    fn unmeasured_genes_are_neither_gained_nor_lost() {
        let t = |list: &[(&str, f64)]| TranscriptomicsSummary {
            gene_stats: list
                .iter()
                .map(|(g, m)| (g.to_string(), GeneStats { mean: *m, std: 0.0, max: *m }))
                .collect(),
            ..Default::default()
        };
        let d = diff_transcriptomics(
            &t(&[("ON", 9.0), ("OFF", 0.1), ("BOTH", 5.0), ("NEW", 7.0)]),
            &t(&[("ON", 0.2), ("OFF", 8.0), ("BOTH", 6.0)]),
            1.0,
        );
        assert_eq!((d.gained_genes, d.lost_genes), (vec!["ON".to_string()], vec!["OFF".to_string()]));
        assert_eq!(d.shared_expressed_genes, 1);
    }
}
