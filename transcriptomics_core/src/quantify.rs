//! Gene quantification: parse GTF/GFF3 annotations and count BAM reads per gene.
//!
//! Follows the "union" rule of htseq-count on exons.
//!
//! # Reference
//! Anders S, Pyl PT, Huber W (2015) HTSeq — a Python framework to work with
//! high-throughput sequencing data. Bioinformatics 31(2):166–169.

use std::collections::HashMap;
use std::path::Path;

use anyhow::{Context, Result};
use serde::{Deserialize, Serialize};

use biomics_core::normalize_chrom;
use biomics_core::parse::{ByteLines, TabFields};

// ── Public types ──────────────────────────────────────────────────────────────

/// A gene interval from a GTF/GFF3 file.
#[derive(Debug, Clone)]
pub struct GeneInterval {
    pub chrom: String,
    pub start: u64, // 0-based
    pub end: u64,   // exclusive
    pub gene_id: String,
    pub gene_name: Option<String>,
    pub strand: u8, // b'+' or b'-'
    /// Merged exons, sorted; the whole gene when no exon is annotated.
    pub exons: Vec<(u64, u64)>,
}

/// Summary statistics for a gene quantification run.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct QuantSummary {
    /// Usable fragments in the BAM file.
    pub total_reads: u64,
    pub assigned_reads: u64,
    pub assignment_rate: f64,
    pub ambiguous_reads: u64,
    pub no_feature_reads: u64,
    pub n_genes_detected: u64,
    pub top_genes: Vec<(String, u64)>,
}

// ── GTF / GFF3 parser ─────────────────────────────────────────────────────────

/// Parse a GTF or GFF3 annotation file (plain or `.gz`).
pub fn parse_gtf(path: &Path) -> Result<Vec<GeneInterval>> {
    let data = biomics_core::open_input(path)?;
    let genes = parse_gtf_bytes(&data)?;
    anyhow::ensure!(!genes.is_empty(), "no gene or exon record in annotation '{}'", path.display());
    Ok(genes)
}

/// Parse GTF/GFF3 from an in-memory byte slice (also used by unit tests).
pub fn parse_gtf_bytes(data: &[u8]) -> Result<Vec<GeneInterval>> {
    // GFF3 links exons to genes through their transcripts.
    let mut parent: HashMap<String, String> = HashMap::new();
    let mut genes: HashMap<String, GeneInterval> = HashMap::new();
    // (parent id, chromosome, interval, strand) of GFF3 exons
    let mut orphans: Vec<(String, String, (u64, u64), u8)> = Vec::new();

    for line in ByteLines::new(data) {
        if line.is_empty() || line[0] == b'#' {
            continue;
        }
        let fields: Vec<&str> = TabFields::new(line).map(|f| std::str::from_utf8(f).unwrap_or("")).collect();
        let [chrom, _, feature, start, end, _, strand, _, attrs, ..] = fields[..] else { continue };
        // 1-based inclusive → 0-based half-open.
        let (Ok(start), Ok(end)) = (start.parse::<u64>(), end.parse::<u64>()) else { continue };
        if start == 0 || end < start {
            continue;
        }
        let span = (start - 1, end);
        let strand = if strand == "-" { b'-' } else { b'+' };

        let gtf = attrs.contains('"');
        // Ensembl GFF3 also uses "ncRNA_gene" and "pseudogene".
        let feature = if !gtf && feature.ends_with("gene") { "gene" } else { feature };
        let (gene_id, gene_name) = if gtf { parse_gtf_attrs(attrs) } else { parse_gff3_attrs(attrs) };
        if !gtf && feature != "gene" {
            let id = gff3_value(attrs, "ID");
            let parents = gff3_value(attrs, "Parent");
            match (feature, id, parents) {
                ("exon", _, Some(p)) => {
                    let first = p.split(',').next().unwrap_or(p);
                    orphans.push((first.to_owned(), chrom.to_owned(), span, strand));
                }
                (_, Some(id), Some(p)) => {
                    parent.insert(id.to_owned(), p.to_owned());
                }
                _ => {}
            }
            continue;
        }
        let Some(gene_id) = gene_id.filter(|_| feature == "gene" || feature == "exon") else { continue };
        if !gtf {
            // Children refer to the ID, which need not be the gene_id.
            if let Some(id) = gff3_value(attrs, "ID").filter(|id| *id != gene_id) {
                parent.insert(id.to_owned(), gene_id.clone());
            }
        }
        let gene = genes.entry(gene_id.clone()).or_insert_with(|| GeneInterval {
            chrom: chrom.to_owned(),
            start: span.0,
            end: span.1,
            gene_id,
            gene_name: None,
            strand,
            exons: Vec::new(),
        });
        // The PAR genes occur on X and Y under one id; keep the first copy.
        if gene.chrom != chrom {
            continue;
        }
        gene.start = gene.start.min(span.0);
        gene.end = gene.end.max(span.1);
        if gene.gene_name.is_none() {
            gene.gene_name = gene_name;
        }
        if feature == "exon" {
            gene.exons.push(span);
        }
    }

    for (mut id, chrom, span, strand) in orphans {
        for _ in 0..4 {
            match parent.get(&id) {
                Some(p) if !genes.contains_key(&id) => id = p.clone(),
                _ => break,
            }
        }
        if let Some(g) = genes.get_mut(&id).filter(|g| g.chrom == chrom && g.strand == strand) {
            g.exons.push(span);
        }
    }

    let mut intervals: Vec<GeneInterval> = genes.into_values().collect();
    for g in &mut intervals {
        g.exons.sort_unstable();
        g.exons.dedup_by(|next, prev| {
            let overlap = next.0 <= prev.1;
            if overlap {
                prev.1 = prev.1.max(next.1);
            }
            overlap
        });
        if g.exons.is_empty() {
            g.exons.push((g.start, g.end));
        }
    }
    intervals.sort_unstable_by(|a, b| {
        (&a.chrom, a.start, &a.gene_id).cmp(&(&b.chrom, b.start, &b.gene_id))
    });
    Ok(intervals)
}

// ── Attribute parsers ─────────────────────────────────────────────────────────

/// Parse GTF attribute string: `key "value"; key2 "value2"; …`
/// Returns (gene_id, gene_name).
fn parse_gtf_attrs(text: &str) -> (Option<String>, Option<String>) {
    let mut gene_id: Option<String> = None;
    let mut gene_name: Option<String> = None;

    for part in text.split(';') {
        let part = part.trim();
        if part.is_empty() {
            continue;
        }
        if let Some(rest) = part.strip_prefix("gene_id") {
            gene_id = extract_quoted_value(rest);
        } else if let Some(rest) = part.strip_prefix("gene_name") {
            gene_name = extract_quoted_value(rest);
        }
    }

    (gene_id, gene_name)
}

fn gff3_value<'a>(attrs: &'a str, key: &str) -> Option<&'a str> {
    attrs
        .split(';')
        .filter_map(|p| p.trim().split_once('='))
        .find(|(k, v)| *k == key && !v.is_empty())
        .map(|(_, v)| v)
}

/// Gene id and name from GFF3 attributes: `key=value;key2=value2;…`
fn parse_gff3_attrs(attrs: &str) -> (Option<String>, Option<String>) {
    let first = |keys: &[&str]| keys.iter().find_map(|k| gff3_value(attrs, k)).map(str::to_owned);
    (first(&["gene_id", "ID", "gene"]), first(&["gene_name", "Name", "gene"]))
}

/// Extract the quoted value from a GTF attribute fragment like ` "TP53"`.
fn extract_quoted_value(s: &str) -> Option<String> {
    let s = s.trim();
    let inner = s
        .strip_prefix('"')
        .and_then(|s| s.strip_suffix('"'))
        .unwrap_or(s);
    if inner.is_empty() {
        None
    } else {
        Some(inner.to_owned())
    }
}

// ── Read counting ─────────────────────────────────────────────────────────────

/// Which strand a read (or the first read of a pair) comes from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Strandedness {
    #[default]
    Unstranded,
    /// Reads have the orientation of the gene (e.g. ligation protocols).
    Forward,
    /// Reads are antisense to the gene (e.g. dUTP, TruSeq Stranded).
    Reverse,
}

/// Reads per gene, with what happened to the remaining reads.
#[derive(Debug, Clone, Default)]
pub struct GeneCounts {
    /// Every annotated gene, including those without reads.
    pub counts: ahash::AHashMap<String, u64>,
    /// Primary, non-duplicate fragments above the MAPQ threshold.
    pub total: u64,
    /// Overlapping exons of more than one gene.
    pub ambiguous: u64,
    /// Overlapping no exon.
    pub no_feature: u64,
}

/// Exons of all genes on one chromosome, sorted by start.
struct ExonIndex<'a> {
    /// (start, end, gene index)
    exons: Vec<(u64, u64, usize)>,
    /// Largest end among `exons[..=i]`; bounds the backward search.
    max_end: Vec<u64>,
    genes: &'a [GeneInterval],
}

impl<'a> ExonIndex<'a> {
    fn build(genes: &'a [GeneInterval]) -> HashMap<&'a str, Self> {
        let mut by_chrom: HashMap<&str, Self> = HashMap::new();
        for (i, g) in genes.iter().enumerate() {
            by_chrom
                .entry(normalize_chrom(&g.chrom))
                .or_insert_with(|| Self { exons: Vec::new(), max_end: Vec::new(), genes })
                .exons
                .extend(g.exons.iter().map(|&(s, e)| (s, e, i)));
        }
        for index in by_chrom.values_mut() {
            index.exons.sort_unstable();
            index.max_end = index
                .exons
                .iter()
                .scan(0, |m, e| {
                    *m = e.1.max(*m);
                    Some(*m)
                })
                .collect();
        }
        by_chrom
    }

    /// Add the genes with an exon overlapping `start..end` on a fitting strand.
    fn overlapping(&self, (start, end): (u64, u64), strand: Option<u8>, hits: &mut Vec<usize>) {
        let mut i = self.exons.partition_point(|e| e.0 < end);
        while i > 0 && self.max_end[i - 1] > start {
            i -= 1;
            let (_, exon_end, gene) = self.exons[i];
            if exon_end > start
                && strand.is_none_or(|s| self.genes[gene].strand == s)
                && !hits.contains(&gene)
            {
                hits.push(gene);
            }
        }
    }
}

/// Count fragments per gene in a BAM file (no index or sorting required).
///
/// The rules are those of htseq-count's "union" mode: a fragment counts for a
/// gene when its aligned blocks touch exons of that gene and of no other gene.
/// Introns skipped by the alignment do not count as overlap. A mapped pair is
/// counted once, by its first read. Chromosome names match with or without
/// the `chr` prefix.
pub fn count_reads(
    bam_path: &Path,
    genes: &[GeneInterval],
    strandedness: Strandedness,
    min_mapq: u8,
) -> Result<GeneCounts> {
    use noodles_bam as bam;

    let mut reader = bam::io::reader::Builder
        .build_from_path(bam_path)
        .with_context(|| format!("cannot open BAM file: {}", bam_path.display()))?;
    let header = reader.read_header().context("failed to read BAM header")?;

    let index = ExonIndex::build(genes);
    let chroms: Vec<Option<&ExonIndex>> = header
        .reference_sequences()
        .iter()
        .map(|(name, _)| index.get(normalize_chrom(&name.to_string())))
        .collect();
    anyhow::ensure!(
        genes.is_empty() || chroms.iter().any(Option::is_some),
        "the BAM file and the annotation share no chromosome name"
    );

    let mut per_gene = vec![0u64; genes.len()];
    let mut out = GeneCounts::default();
    let mut hits = Vec::new();
    for result in reader.record_bufs(&header) {
        let record = result.context("failed to read BAM record")?;
        let flags = record.flags();
        if flags.is_unmapped()
            || flags.is_secondary()
            || flags.is_supplementary()
            || flags.is_duplicate()
            || (flags.is_segmented() && flags.is_last_segment() && !flags.is_mate_unmapped())
            || record.mapping_quality().map_or(0, |m| m.get()) < min_mapq
        {
            continue;
        }
        let (Some(ref_id), Some(start)) = (record.reference_sequence_id(), record.alignment_start())
        else {
            continue;
        };
        out.total += 1;

        // The second read of a pair is antisense to the first.
        let read_minus = flags.is_reverse_complemented()
            != (flags.is_segmented() && flags.is_last_segment());
        let strand = match strandedness {
            Strandedness::Unstranded => None,
            Strandedness::Forward => Some(if read_minus { b'-' } else { b'+' }),
            Strandedness::Reverse => Some(if read_minus { b'+' } else { b'-' }),
        };

        hits.clear();
        if let Some(Some(exons)) = chroms.get(ref_id) {
            for block in aligned_blocks(usize::from(start) as u64 - 1, record.cigar()) {
                exons.overlapping(block, strand, &mut hits);
            }
        }
        match hits[..] {
            [] => out.no_feature += 1,
            [gene] => per_gene[gene] += 1,
            _ => out.ambiguous += 1,
        }
    }

    out.counts = genes.iter().zip(per_gene).map(|(g, n)| (g.gene_id.clone(), n)).collect();
    Ok(out)
}

/// Reference intervals (0-based, half-open) covered by aligned bases.
fn aligned_blocks(start: u64, cigar: &noodles_sam::alignment::record_buf::Cigar) -> Vec<(u64, u64)> {
    use noodles_sam::alignment::record::cigar::op::Kind;

    let mut blocks = Vec::new();
    let mut pos = start;
    for op in cigar.as_ref() {
        let len = op.len() as u64;
        match op.kind() {
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                blocks.push((pos, pos + len));
                pos += len;
            }
            Kind::Deletion | Kind::Skip => pos += len,
            _ => {}
        }
    }
    blocks
}

/// Parse a GTF/GFF3 annotation and count the fragments of a BAM file.
///
/// Fragments with a mapping quality below `min_mapq` are ignored.
pub fn quantify(
    bam_path: &Path,
    gtf_path: &Path,
    strandedness: Strandedness,
    min_mapq: u8,
) -> Result<(Vec<GeneInterval>, GeneCounts)> {
    let genes = parse_gtf(gtf_path)?;
    let counts = count_reads(bam_path, &genes, strandedness, min_mapq)?;
    Ok((genes, counts))
}

// ── Summary ───────────────────────────────────────────────────────────────────

/// Build a [`QuantSummary`]; `genes` supplies the gene names.
pub fn summarize_quant(genes: &[GeneInterval], counts: &GeneCounts) -> QuantSummary {
    let mut top: Vec<(String, u64)> = genes
        .iter()
        .filter_map(|g| {
            let n = *counts.counts.get(&g.gene_id)?;
            (n > 0).then(|| (g.gene_name.clone().unwrap_or_else(|| g.gene_id.clone()), n))
        })
        .collect();
    let n_genes_detected = top.len() as u64;
    let assigned_reads: u64 = top.iter().map(|t| t.1).sum();
    top.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
    top.truncate(20);

    QuantSummary {
        total_reads: counts.total,
        assigned_reads,
        assignment_rate: assigned_reads as f64 / counts.total.max(1) as f64,
        ambiguous_reads: counts.ambiguous,
        no_feature_reads: counts.no_feature,
        n_genes_detected,
        top_genes: top,
    }
}

// ── Tests ─────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;

    /// Minimal GTF with two genes (3 feature lines total).
    const MINIMAL_GTF: &[u8] = b"\
chr1\tENSEMBL\tgene\t1001\t2000\t.\t+\t.\tgene_id \"ENSG00000001\"; gene_name \"BRCA1\";\n\
chr1\tENSEMBL\texon\t1001\t1500\t.\t+\t.\tgene_id \"ENSG00000001\"; gene_name \"BRCA1\";\n\
chr2\tENSEMBL\tgene\t5001\t6000\t.\t-\t.\tgene_id \"ENSG00000002\"; gene_name \"TP53\";\n\
";

    #[test]
    fn parse_gtf_basic() {
        let intervals = parse_gtf_bytes(MINIMAL_GTF).expect("should parse");

        // Should have exactly 2 genes (exon merged into gene).
        assert_eq!(intervals.len(), 2);

        // Find BRCA1
        let brca1 = intervals
            .iter()
            .find(|g| g.gene_id == "ENSG00000001")
            .expect("BRCA1 not found");

        assert_eq!(brca1.chrom, "chr1");
        // GTF 1-based 1001 → 0-based 1000
        assert_eq!(brca1.start, 1000);
        // GTF 1-based end 2000 → exclusive 2000
        assert_eq!(brca1.end, 2000);
        assert_eq!(brca1.gene_name.as_deref(), Some("BRCA1"));
        assert_eq!(brca1.strand, b'+');

        // Find TP53
        let tp53 = intervals
            .iter()
            .find(|g| g.gene_id == "ENSG00000002")
            .expect("TP53 not found");
        assert_eq!(tp53.chrom, "chr2");
        assert_eq!(tp53.start, 5000);
        assert_eq!(tp53.end, 6000);
        assert_eq!(tp53.strand, b'-');
    }

    #[test]
    fn gff3_exons_reach_their_gene_through_the_transcript() {
        let gff = b"##gff-version 3\n\
1\tE\tgene\t101\t900\t.\t+\t.\tID=gene:G1;Name=ABC;gene_id=G1\n\
1\tE\tmRNA\t101\t900\t.\t+\t.\tID=transcript:T1;Parent=gene:G1\n\
1\tE\texon\t101\t200\t.\t+\t.\tParent=transcript:T1\n\
1\tE\texon\t801\t900\t.\t+\t.\tParent=transcript:T1\n";
        let genes = parse_gtf_bytes(gff).unwrap();
        assert_eq!(genes.len(), 1);
        assert_eq!((genes[0].gene_id.as_str(), genes[0].gene_name.as_deref()), ("G1", Some("ABC")));
        assert_eq!(genes[0].exons, [(100, 200), (800, 900)]);
    }

    /// Reads as (flags, 1-based start, CIGAR).
    fn count(gtf: &str, reads: &[(u16, usize, &str)], s: Strandedness, name: &str) -> GeneCounts {
        use noodles_sam::{self as sam, alignment::io::Write as _};
        let mut text = String::from("@SQ\tSN:1\tLN:100000\n");
        for (i, (flags, pos, cigar)) in reads.iter().enumerate() {
            let mate = if flags & 1 != 0 { "=\t500\t0" } else { "*\t0\t0" };
            text += &format!("r{i}\t{flags}\t1\t{pos}\t60\t{cigar}\t{mate}\t*\t*\n");
        }
        let mut reader = sam::io::Reader::new(text.as_bytes());
        let header = reader.read_header().unwrap();
        let path = std::env::temp_dir().join(format!("multiomics_quant_{name}_{}.bam", std::process::id()));
        let mut writer = noodles_bam::io::writer::Builder.build_from_path(&path).unwrap();
        writer.write_header(&header).unwrap();
        for r in reader.record_bufs(&header) {
            writer.write_alignment_record(&header, &r.unwrap()).unwrap();
        }
        writer.try_finish().unwrap();
        let out = count_reads(&path, &parse_gtf_bytes(gtf.as_bytes()).unwrap(), s, 10).unwrap();
        std::fs::remove_file(path).unwrap();
        out
    }

    fn exon(gene: &str, start: u64, end: u64, strand: char) -> String {
        format!("chr1\tx\texon\t{start}\t{end}\t.\t{strand}\t.\tgene_id \"{gene}\";\n")
    }

    #[test]
    fn only_aligned_bases_in_exons_count() {
        // LONG spans everything; NESTED lies in its intron, AFTER starts late.
        let gtf = exon("LONG", 101, 200, '+')
            + &exon("LONG", 9001, 9100, '+')
            + &exon("NESTED", 1001, 1100, '-')
            + &exon("AFTER", 9051, 9200, '-');
        let reads = [
            (0, 1010, "50M"),            // NESTED, inside LONG's intron
            (0, 9010, "30M"),            // LONG, after shorter genes have ended
            (0, 171, "30M8800N20M"),     // LONG, spliced across NESTED
            (0, 9060, "30M"),            // LONG or AFTER
            (0, 5000, "50M"),            // intron
            (1024, 1010, "50M"),         // duplicate
        ];
        let c = count(&gtf, &reads, Strandedness::Unstranded, "exons");
        assert_eq!((c.counts["LONG"], c.counts["NESTED"], c.counts["AFTER"]), (2, 1, 0));
        assert_eq!((c.total, c.ambiguous, c.no_feature), (5, 1, 1));
    }

    #[test]
    fn strand_and_pairs_are_respected() {
        let gtf = exon("PLUS", 101, 200, '+') + &exon("MINUS", 101, 200, '-');
        // One pair (first read forward), then one reverse single read.
        let reads = [(99, 110, "50M"), (147, 140, "50M"), (16, 110, "50M")];
        let of = |s, name| {
            let c = count(&gtf, &reads, s, name);
            (c.counts["PLUS"], c.counts["MINUS"], c.ambiguous)
        };
        assert_eq!(of(Strandedness::Forward, "fwd"), (1, 1, 0));
        assert_eq!(of(Strandedness::Reverse, "rev"), (1, 1, 0));
        assert_eq!(of(Strandedness::Unstranded, "un"), (0, 0, 2));
        let c = count(&gtf, &reads[..2], Strandedness::Reverse, "pair");
        assert_eq!((c.counts["MINUS"], c.total), (1, 1));
    }

    #[test]
    fn quant_summary() {
        let genes = parse_gtf_bytes(MINIMAL_GTF).unwrap();
        let counts = GeneCounts {
            counts: [("ENSG00000001".to_owned(), 300), ("ENSG00000002".to_owned(), 0)].into_iter().collect(),
            total: 1000,
            ambiguous: 100,
            no_feature: 600,
        };
        let s = summarize_quant(&genes, &counts);
        assert_eq!((s.total_reads, s.assigned_reads, s.n_genes_detected), (1000, 300, 1));
        assert!((s.assignment_rate - 0.3).abs() < 1e-12);
        assert_eq!(s.top_genes, [("BRCA1".to_owned(), 300)]);
    }
}
