//! Circular overview of the human genome.

use std::collections::HashMap;
use std::f64::consts::{FRAC_PI_2, TAU};
use std::fmt::Write;

use biomics_core::normalize_chrom;
use epigenomics_core::EpigenomicsSummary;
use genomics_core::GenomicsSummary;

use super::svg::{compact, thousands};

const CENTRE: f64 = 260.0;
/// Inner radii of the chromosome, methylation and variant rings.
const R_CHROM: f64 = 140.0;
const R_METH: f64 = 160.0;
const R_VARIANTS: f64 = 200.0;
const TRACK: f64 = 32.0;

/// Chromosome lengths in Mb (GRCh38).
const CHROMS: [(&str, f64); 24] = [
    ("1", 248.9),
    ("2", 242.2),
    ("3", 198.3),
    ("4", 190.2),
    ("5", 181.5),
    ("6", 170.8),
    ("7", 159.3),
    ("8", 145.1),
    ("9", 138.4),
    ("10", 133.8),
    ("11", 135.1),
    ("12", 133.3),
    ("13", 114.4),
    ("14", 107.0),
    ("15", 102.0),
    ("16", 90.3),
    ("17", 83.3),
    ("18", 80.4),
    ("19", 58.6),
    ("20", 64.4),
    ("21", 46.7),
    ("22", 50.8),
    ("X", 156.0),
    ("Y", 57.2),
];

/// Variant density and methylation around the genome, or `None` when no
/// chromosome of the input is a human one. Chromosomes without data stay empty.
pub fn circos(genomics: Option<&GenomicsSummary>, epigen: Option<&EpigenomicsSummary>) -> Option<String> {
    fn index<V>(map: Option<&HashMap<String, V>>) -> HashMap<&str, &V> {
        map.into_iter().flatten().map(|(k, v)| (normalize_chrom(k), v)).collect()
    }
    let variants = index(genomics.map(|g| &g.per_chrom));
    let meth = index(epigen.map(|e| &e.per_chrom));
    let density = |name: &str, mb: f64| variants.get(name).map(|d| (d.total, d.total as f64 / mb));
    if !CHROMS.iter().any(|(c, _)| variants.contains_key(c) || meth.contains_key(c)) {
        return None;
    }
    let max = CHROMS.iter().filter_map(|(c, mb)| density(c, *mb)).map(|d| d.1).fold(0.0, f64::max);

    let size = CENTRE * 2.0;
    let mut out = format!(
        "<svg class=\"chart\" viewBox=\"0 0 {size} {size}\" style=\"max-width:{size}px\" role=\"img\" \
         aria-label=\"Variant density and methylation by chromosome\">"
    );
    const GAP: f64 = 0.022;
    let total: f64 = CHROMS.iter().map(|c| c.1).sum();
    let mut angle = -FRAC_PI_2;
    for (name, mb) in CHROMS {
        let arc = mb / total * (TAU - GAP * CHROMS.len() as f64);
        let (a, b) = (angle, angle + arc);
        angle = b + GAP;
        ring(&mut out, R_CHROM, R_CHROM + 10.0, a, b, "fill=\"var(--axis)\"", &format!("Chromosome {name}"));
        let (r, mid) = (R_CHROM - 14.0, (a + b) / 2.0);
        let _ = write!(
            out,
            "<text x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\" dominant-baseline=\"central\">{name}</text>",
            CENTRE + r * mid.cos(),
            CENTRE + r * mid.sin()
        );
        if let Some(m) = meth.get(name) {
            let pct = m.mean_methylation;
            let style = format!("fill=\"var(--s2)\" fill-opacity=\"{:.2}\"", (pct / 100.0).clamp(0.05, 1.0));
            ring(&mut out, R_METH, R_METH + TRACK, a, b, &style, &format!("Chr {name}: {pct:.1}% methylated"));
        }
        if let Some((n, d)) = density(name, mb).filter(|d| d.0 > 0) {
            let title = format!("Chr {name}: {} variants, {} per Mb", thousands(n), compact(d));
            let outer = R_VARIANTS + (d / max * (TRACK + 14.0)).max(2.0);
            ring(&mut out, R_VARIANTS, outer, a, b, "fill=\"var(--bar)\"", &title);
        }
    }
    let _ = write!(
        out,
        "<text x=\"{CENTRE}\" y=\"{}\" text-anchor=\"middle\" class=\"onplot\">{}</text>\
         <text x=\"{CENTRE}\" y=\"{}\" text-anchor=\"middle\" class=\"onplot\">{}</text></svg>",
        CENTRE - 6.0,
        genomics.map_or(String::new(), |g| format!("{} variants", compact(g.total_variants as f64))),
        CENTRE + 14.0,
        epigen.map_or(String::new(), |e| format!("{:.1}% methylation", e.global_methylation_pct)),
    );
    let mut key = String::from("<p class=\"key\">");
    if genomics.is_some() {
        key.push_str("<i style=\"background:var(--bar)\"></i>Variants per Mb (outer ring, height) ");
    }
    if epigen.is_some() {
        key.push_str("<i style=\"background:var(--s2)\"></i>Mean methylation (middle ring, strength)");
    }
    Some(out + &key + "</p>")
}

fn ring(out: &mut String, inner: f64, outer: f64, a: f64, b: f64, style: &str, title: &str) {
    let at = |r: f64, t: f64| format!("{:.2} {:.2}", CENTRE + r * t.cos(), CENTRE + r * t.sin());
    let _ = write!(
        out,
        "<path d=\"M{}A{inner} {inner} 0 0 1 {}L{}A{outer:.2} {outer:.2} 0 0 0 {}Z\" {style}>\
         <title>{title}</title></path>",
        at(inner, a),
        at(inner, b),
        at(outer, b),
        at(outer, a)
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use epigenomics_core::ChromMethylation;

    #[test]
    fn missing_data_is_not_drawn_as_methylation() {
        let mut e = EpigenomicsSummary::default();
        e.per_chrom.insert(
            "chr3".into(),
            ChromMethylation { total_sites: 1, sum_methylation: 10.0, mean_methylation: 10.0 },
        );
        let svg = circos(None, Some(&e)).unwrap();
        assert_eq!(svg.matches("% methylated").count(), 1);
        assert!(!svg.contains("variants"));
    }

    #[test]
    fn other_genomes_have_no_circos() {
        let mut g = GenomicsSummary::default();
        g.per_chrom.insert("scaffold_1".into(), Default::default());
        assert!(circos(Some(&g), None).is_none());
    }
}
