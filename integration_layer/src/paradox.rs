use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};

use transcriptomics_core::{significant_de, DeThresholds};

use crate::Modalities;

/// Classification of why a gene is flagged as paradoxical or multi-hit.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum ParadoxKind {
    /// Mean methylation > 70 % at the annotated CpGs, yet mean TPM > 10. If the
    /// CpGs lie in the promoter the gene should be silent; in the gene body
    /// methylation accompanies transcription.
    MethylatedButExpressed,

    /// High-impact variant in one of the 10 % most highly expressed genes.
    /// Possible gain of function, dominant negative or haploinsufficiency.
    VariantInActiveGene,

    /// High-impact variant in a gene with mean TPM < 1: the variant may have
    /// silenced it, or the gene is inactive in this tissue anyway.
    VariantInSilentGene,

    /// Strong differential expression without a high-impact variant, which
    /// points to an epigenetic, regulatory or post-transcriptional cause.
    DifferentialWithoutVariant,

    /// High-impact variant without differential expression (|log2FC| < 0.5):
    /// a passenger, or compensated by the other allele.
    VariantWithoutExpression,

    /// Two or more of: high-impact variant, significant differential
    /// expression, methylation > 70 %. Highest-priority candidates.
    MultiHit { n_modalities: u8 },
}

/// A gene flagged with a biological paradox or multi-modal convergence signal.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GeneParadox {
    pub gene: String,
    pub kind: ParadoxKind,
    /// Supporting evidence values (TPM, methylation%, QUAL, log2FC, etc.)
    pub evidence: ParadoxEvidence,
    /// Plain-English one-line summary for the report.
    pub summary: String,
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct ParadoxEvidence {
    pub mean_tpm: Option<f64>,
    pub mean_methylation: Option<f64>,
    pub max_variant_qual: Option<f32>,
    pub log2_fold_change: Option<f64>,
    pub padj: Option<f64>,
    pub n_modalities_hit: u8,
}

/// Detect multi-modal paradoxes.
///
/// Sorted by priority: multi-hit genes first (most modalities on top), then
/// alphabetically.
pub fn detect_paradoxes(m: &Modalities, de_cutoffs: &DeThresholds) -> Vec<GeneParadox> {
    let mut gene_max_qual: HashMap<&str, f32> = HashMap::new();
    let mut variant_genes: HashSet<&str> = HashSet::new();
    if let Some(g) = m.genomics {
        variant_genes.extend(g.high_impact_genes.iter().map(String::as_str));
        for v in &g.high_impact {
            if let Some(gene) = &v.gene {
                let q = gene_max_qual.entry(gene).or_insert(0.0);
                *q = q.max(v.qual);
            }
        }
    }
    // "No variant" is only evidence when the VCF names genes at all.
    let variants_known = m.genomics.is_some_and(|g| !g.gene_variant_counts.is_empty());

    let no_stats = Default::default();
    let gene_stats = m.transcriptomics.map_or(&no_stats, |t| &t.gene_stats);
    let no_methylation = Default::default();
    let meth_map = m.epigenomics.map_or(&no_methylation, |e| &e.gene_methylation);

    // 90th percentile among expressed genes; meaningless for tiny matrices.
    let mut expressed: Vec<f64> =
        gene_stats.values().map(|s| s.mean).filter(|&t| t >= 1.0).collect();
    expressed.sort_unstable_by(f64::total_cmp);
    let p90_tpm = if expressed.len() >= 10 {
        expressed[(0.9 * expressed.len() as f64) as usize]
    } else {
        f64::INFINITY
    };

    let de = m.transcriptomics.and_then(|t| t.diff_expr.as_deref()).unwrap_or_default();
    // Without replicates a fold change alone is too weak to build on.
    let tested = de.iter().any(|r| !r.padj.is_nan());
    let de_sig: HashMap<&str, (f64, f64)> = if tested {
        significant_de(de, de_cutoffs)
            .into_iter()
            .map(|r| (r.gene_id.as_str(), (r.log2_fold_change, r.padj)))
            .collect()
    } else {
        HashMap::new()
    };
    let de_all: HashMap<&str, f64> = de
        .iter()
        .filter(|r| r.log2_fold_change.is_finite())
        .map(|r| (r.gene_id.as_str(), r.log2_fold_change))
        .collect();

    let all_genes: HashSet<&str> = variant_genes
        .iter()
        .copied()
        .chain(gene_stats.keys().map(String::as_str))
        .chain(meth_map.keys().map(String::as_str))
        .collect();

    let mut paradoxes: Vec<GeneParadox> = Vec::new();

    for gene in all_genes {
        let mean_tpm = gene_stats.get(gene).map(|s| s.mean);
        let mean_meth = meth_map.get(gene).copied();
        let max_qual = gene_max_qual.get(gene).copied();
        let qual_note = match max_qual {
            Some(q) if q > 0.0 => format!(" (QUAL={q:.0})"),
            _ => String::new(),
        };
        let in_variants = variant_genes.contains(gene);
        let de_result = de_sig.get(gene);
        let de_log2fc = de_result.map(|(l, _)| *l);
        let de_padj = de_result.map(|(_, p)| *p);

        // Being expressed is not an abnormality, so TPM alone does not count.
        let n_modalities = u8::from(in_variants)
            + u8::from(de_result.is_some())
            + u8::from(mean_meth.is_some_and(|m| m > 70.0));

        let base_evidence = ParadoxEvidence {
            mean_tpm,
            mean_methylation: mean_meth,
            max_variant_qual: max_qual,
            log2_fold_change: de_log2fc,
            padj: de_padj,
            n_modalities_hit: n_modalities,
        };

        // MethylatedButExpressed
        if let (Some(meth), Some(tpm)) = (mean_meth, mean_tpm) {
            if meth > 70.0 && tpm > 10.0 {
                let summary = format!(
                    "{gene}: mean methylation={meth:.1}% but mean TPM={tpm:.1} \
                     — unexpected if the annotated CpGs lie in the promoter",
                );
                paradoxes.push(GeneParadox {
                    gene: gene.to_string(),
                    kind: ParadoxKind::MethylatedButExpressed,
                    evidence: base_evidence.clone(),
                    summary,
                });
            }
        }

        // VariantInActiveGene
        if in_variants {
            if let Some(tpm) = mean_tpm {
                if tpm >= p90_tpm {
                    let summary = format!(
                        "{gene}: high-impact variant{qual_note} in one of the 10% most highly \
                         expressed genes (TPM={tpm:.1})",
                    );
                    paradoxes.push(GeneParadox {
                        gene: gene.to_string(),
                        kind: ParadoxKind::VariantInActiveGene,
                        evidence: base_evidence.clone(),
                        summary,
                    });
                }

                // VariantInSilentGene
                if tpm < 1.0 {
                    let summary = format!(
                        "{gene}: high-impact variant{qual_note} but the gene is silent \
                         (mean TPM={tpm:.2}) — loss caused by the variant, or a gene inactive in \
                         this tissue",
                    );
                    paradoxes.push(GeneParadox {
                        gene: gene.to_string(),
                        kind: ParadoxKind::VariantInSilentGene,
                        evidence: base_evidence.clone(),
                        summary,
                    });
                }
            }
        }

        // DifferentialWithoutVariant
        if let Some((lfc, pj)) = de_result {
            if variants_known && !in_variants {
                let summary = format!(
                    "{gene}: |log2FC|={lfc:.2} (padj={pj:.2e}) but no high-impact variant detected \
                     — epigenetic or post-transcriptional driver likely",
                    lfc = lfc.abs(),
                );
                paradoxes.push(GeneParadox {
                    gene: gene.to_string(),
                    kind: ParadoxKind::DifferentialWithoutVariant,
                    evidence: base_evidence.clone(),
                    summary,
                });
            }
        }

        // VariantWithoutExpression: gene in high_impact AND DE data exists AND |log2FC| < 0.5
        if in_variants && tested {
            if let Some(&lfc) = de_all.get(gene) {
                if lfc.abs() < 0.5 {
                    let summary = format!(
                        "{gene}: high-impact variant{qual_note} but no differential \
                         expression (|log2FC|={lfc:.2}) — variant may be a passenger or \
                         functionally compensated",
                        lfc = lfc.abs(),
                    );
                    paradoxes.push(GeneParadox {
                        gene: gene.to_string(),
                        kind: ParadoxKind::VariantWithoutExpression,
                        evidence: base_evidence.clone(),
                        summary,
                    });
                }
            }
        }

        // MultiHit: n_modalities >= 2
        if n_modalities >= 2 {
            let summary = format!(
                "{gene}: abnormal in {n_modalities} modalities \
                 — high-priority multi-hit candidate",
            );
            paradoxes.push(GeneParadox {
                gene: gene.to_string(),
                kind: ParadoxKind::MultiHit { n_modalities },
                evidence: base_evidence,
                summary,
            });
        }
    }

    paradoxes.sort_by(|a, b| {
        let rank = |p: &GeneParadox| match p.kind {
            ParadoxKind::MultiHit { n_modalities } => 1 + n_modalities,
            _ => 0,
        };
        // Most evidence first, so that a cap drops the weakest single-modality hits.
        rank(b)
            .cmp(&rank(a))
            .then_with(|| b.evidence.n_modalities_hit.cmp(&a.evidence.n_modalities_hit))
            .then_with(|| a.gene.cmp(&b.gene))
    });

    paradoxes
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::testutil::*;

    fn kinds(p: &[GeneParadox], gene: &str) -> Vec<ParadoxKind> {
        p.iter().filter(|p| p.gene == gene).map(|p| p.kind.clone()).collect()
    }

    #[test]
    fn an_expressed_gene_with_a_variant_is_not_a_multi_hit() {
        let g = genomics(&["ACTB"]);
        let t = transcriptomics((0..40).map(|i| (format!("G{i}"), 5.0)).chain([("ACTB".into(), 900.0)]));
        let m = Modalities { genomics: Some(&g), transcriptomics: Some(&t), ..Default::default() };
        let p = detect_paradoxes(&m, &DeThresholds::default());
        assert_eq!(kinds(&p, "ACTB"), [ParadoxKind::VariantInActiveGene]);
    }

    #[test]
    fn all_three_modalities_make_a_triple_hit() {
        let g = genomics(&["X", "Y"]);
        let mut t = transcriptomics([("X".into(), 20.0), ("Y".into(), 20.0), ("Z".into(), 20.0)]);
        t.diff_expr = Some(vec![de("X", -3.0, 1e-6), de("Y", 0.1, 0.9), de("Z", 4.0, 1e-5)]);
        let e = epigenomics([("X".into(), 85.0)]);
        let m = Modalities { genomics: Some(&g), transcriptomics: Some(&t), epigenomics: Some(&e) };
        let p = detect_paradoxes(&m, &DeThresholds::default());
        assert_eq!((p[0].gene.as_str(), &p[0].kind), ("X", &ParadoxKind::MultiHit { n_modalities: 3 }));
        assert_eq!(kinds(&p, "Y"), [ParadoxKind::VariantWithoutExpression]);
        assert_eq!(kinds(&p, "Z"), [ParadoxKind::DifferentialWithoutVariant]);
        // Without genomics "no variant" would be an empty claim.
        let m = Modalities { genomics: None, ..m };
        assert!(kinds(&detect_paradoxes(&m, &DeThresholds::default()), "Z").is_empty());
    }
}
