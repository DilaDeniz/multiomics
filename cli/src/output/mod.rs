mod circos;
mod html;
pub mod json;
mod modules;
mod svg;

pub use html::write_html_report;

use std::collections::HashMap;
use std::hash::BuildHasher;

use biomics_core::normalize_chrom;

/// Entries of a per-chromosome map in the order 1, 2, …, 22, then by name.
fn by_chrom<V, S: BuildHasher>(map: &HashMap<String, V, S>) -> Vec<(&str, &V)> {
    let key = |c: &str| normalize_chrom(c).parse::<u32>().unwrap_or(u32::MAX);
    let mut v: Vec<(&str, &V)> = map.iter().map(|(k, v)| (k.as_str(), v)).collect();
    v.sort_by(|a, b| key(a.0).cmp(&key(b.0)).then(a.0.cmp(b.0)));
    v
}
