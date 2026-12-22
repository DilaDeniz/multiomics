//! Inline SVG charts.
//!
//! Colours are CSS variables of the page, so one chart serves both themes.
//! Every mark has a `<title>`, which browsers show as a tooltip.

use std::fmt::Write;

const LEFT: f64 = 64.0;
const RIGHT: f64 = 16.0;
const TOP: f64 = 14.0;

/// Fixed order of the categorical colours; see the variables in `html.rs`.
pub const N_SERIES: usize = 8;

/// CSS colour of series `i`; everything past the palette is grey.
pub fn series(i: usize) -> String {
    if i < N_SERIES {
        format!("var(--s{})", i + 1)
    } else {
        "var(--muted)".into()
    }
}

pub fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;").replace('"', "&quot;")
}

/// 1234 → "1,234".
pub fn thousands(n: u64) -> String {
    let digits = n.to_string();
    let mut out = String::new();
    for (i, c) in digits.chars().enumerate() {
        if i > 0 && (digits.len() - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(c);
    }
    out
}

/// Short form for axes and bar ends.
pub fn compact(v: f64) -> String {
    let (x, unit) = match v.abs() {
        1e9.. => (v / 1e9, "B"),
        1e6.. => (v / 1e6, "M"),
        1e4.. => (v / 1e3, "K"),
        _ => (v, ""),
    };
    let decimals = match x.abs() {
        100.0.. => 0,
        1.0.. => 1,
        _ => 2,
    };
    let s = format!("{x:.decimals$}");
    let s = if s.contains('.') { s.trim_end_matches('0').trim_end_matches('.') } else { &s };
    format!("{}{unit}", if s == "-0" { "0" } else { s })
}

fn truncate(s: &str, max: usize) -> String {
    if s.chars().count() <= max {
        return s.to_string();
    }
    s.chars().take(max - 1).chain(['…']).collect()
}

/// Round tick positions covering `lo..=hi`.
fn ticks(lo: f64, hi: f64) -> Vec<f64> {
    let raw = (hi - lo).max(1e-12) / 5.0;
    let base = 10f64.powf(raw.log10().floor());
    let step = [1.0, 2.0, 5.0, 10.0].map(|m| m * base).into_iter().find(|s| *s >= raw * 0.999);
    let step = step.unwrap_or(raw);
    let first = (lo / step).ceil() as i64;
    (first..).map(|i| i as f64 * step).take_while(|t| *t <= hi + step * 1e-9).collect()
}

fn open(width: f64, height: f64, name: &str) -> String {
    format!(
        "<svg class=\"chart\" viewBox=\"0 0 {width} {height}\" style=\"max-width:{width}px\" \
         role=\"img\" aria-label=\"{}\">",
        esc(name)
    )
}

fn text(out: &mut String, x: f64, y: f64, anchor: &str, s: &str) {
    let _ = write!(out, "<text x=\"{x:.1}\" y=\"{y:.1}\" text-anchor=\"{anchor}\">{}</text>", esc(s));
}

fn line(out: &mut String, x1: f64, y1: f64, x2: f64, y2: f64, class: &str) {
    let _ = write!(
        out,
        "<line x1=\"{x1:.1}\" y1=\"{y1:.1}\" x2=\"{x2:.1}\" y2=\"{y2:.1}\" class=\"{class}\"/>"
    );
}

/// Vertical bars, for categories with a natural order. `max` fixes the axis.
pub fn columns(name: &str, data: &[(String, f64)], color: usize, unit: &str, max: Option<f64>) -> String {
    let (width, height, bottom) = (900.0, 260.0, 34.0);
    let (pw, ph) = (width - LEFT - RIGHT, height - TOP - bottom);
    let top = max.unwrap_or_else(|| data.iter().map(|d| d.1).filter(|v| v.is_finite()).fold(0.0, f64::max));
    let top = if top > 0.0 { top } else { 1.0 };
    let mut out = open(width, height, name);
    for t in ticks(0.0, top) {
        let y = TOP + ph * (1.0 - t / top);
        line(&mut out, LEFT, y, LEFT + pw, y, "grid");
        text(&mut out, LEFT - 8.0, y + 4.0, "end", &format!("{}{unit}", compact(t)));
    }
    let slot = pw / data.len().max(1) as f64;
    let w = (slot - 2.0).clamp(1.0, 24.0);
    // Skip labels that would collide.
    let longest = data.iter().map(|d| d.0.chars().count()).max().unwrap_or(0).min(14);
    let every = ((longest as f64 * 6.5 + 4.0) / slot).ceil().max(1.0) as usize;
    for (i, (label, v)) in data.iter().enumerate() {
        let x = LEFT + slot * (i as f64 + 0.5);
        if v.is_finite() && *v > 0.0 {
            let h = (v / top).min(1.0) * ph;
            let r = 4f64.min(h).min(w / 2.0);
            let _ = write!(
                out,
                "<path d=\"M{:.1} {:.1}v{:.1}q0 {:.1} {r:.1} {:.1}h{:.1}q{r:.1} 0 {r:.1} {r:.1}v{:.1}z\" \
                 fill=\"{}\"><title>{}: {}{unit}</title></path>",
                x - w / 2.0,
                TOP + ph,
                -(h - r),
                -r,
                -r,
                w - 2.0 * r,
                h - r,
                series(color),
                esc(label),
                compact(*v)
            );
        }
        if i % every == 0 {
            text(&mut out, x, TOP + ph + 18.0, "middle", &truncate(label, 14));
        }
    }
    line(&mut out, LEFT, TOP + ph, LEFT + pw, TOP + ph, "axis");
    out + "</svg>"
}

/// Horizontal bars, for ranked names.
pub fn ranked(name: &str, data: &[(String, f64)], color: usize, unit: &str) -> String {
    const ROW: f64 = 22.0;
    let (width, labels, values) = (900.0, 180.0, 70.0);
    let height = ROW * data.len() as f64 + 8.0;
    let top = data.iter().map(|d| d.1).filter(|v| v.is_finite()).fold(0.0, f64::max);
    let scale = (width - labels - values) / if top > 0.0 { top } else { 1.0 };
    let mut out = open(width, height, name);
    for (i, (label, v)) in data.iter().enumerate() {
        let y = 4.0 + ROW * i as f64;
        let w = if v.is_finite() { v.max(0.0) * scale } else { 0.0 };
        text(&mut out, labels - 8.0, y + 14.0, "end", &truncate(label, 24));
        let _ = write!(
            out,
            "<rect x=\"{labels}\" y=\"{:.1}\" width=\"{w:.1}\" height=\"14\" rx=\"3\" fill=\"{}\">\
             <title>{}: {}{unit}</title></rect>",
            y + 3.0,
            series(color),
            esc(label),
            compact(*v)
        );
        text(&mut out, labels + w + 6.0, y + 14.0, "start", &format!("{}{unit}", compact(*v)));
    }
    line(&mut out, labels, 0.0, labels, height, "axis");
    out + "</svg>"
}

/// One point of a scatter plot.
pub struct Point {
    pub x: f64,
    pub y: f64,
    pub series: usize,
    pub title: String,
}

#[derive(Default)]
pub struct Scatter<'a> {
    pub name: &'a str,
    pub x_label: &'a str,
    pub y_label: &'a str,
    pub radius: f64,
    /// Text drawn on the plot at data coordinates.
    pub labels: Vec<(f64, f64, String)>,
    /// Threshold lines at these x and y values.
    pub x_lines: Vec<f64>,
    pub y_lines: Vec<f64>,
    /// Without meaning in themselves (UMAP), so without tick marks.
    pub hide_ticks: bool,
}

/// Scatter plot. Series past the palette are drawn first, in grey.
pub fn scatter(o: &Scatter, points: &[Point]) -> String {
    let (width, height, bottom) = (640.0, 440.0, 44.0);
    let (pw, ph) = (width - LEFT - RIGHT, height - TOP - bottom);
    let range = |f: &dyn Fn(&Point) -> f64, extra: &[f64]| {
        let all = points.iter().map(f).chain(extra.iter().copied()).filter(|v| v.is_finite());
        let (lo, hi) = all.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), v| (a.min(v), b.max(v)));
        if lo > hi {
            return (0.0, 1.0);
        }
        let pad = ((hi - lo) * 0.05).max(1e-6 * hi.abs().max(1.0));
        (lo - pad, hi + pad)
    };
    let (x0, x1) = range(&|p| p.x, &o.x_lines);
    let (y0, y1) = range(&|p| p.y, &o.y_lines);
    let sx = |x: f64| LEFT + (x - x0) / (x1 - x0) * pw;
    let sy = |y: f64| TOP + (y1 - y) / (y1 - y0) * ph;

    let mut out = open(width, height, o.name);
    if !o.hide_ticks {
        for t in ticks(x0, x1) {
            line(&mut out, sx(t), TOP, sx(t), TOP + ph, "grid");
            text(&mut out, sx(t), TOP + ph + 16.0, "middle", &compact(t));
        }
        for t in ticks(y0, y1) {
            line(&mut out, LEFT, sy(t), LEFT + pw, sy(t), "grid");
            text(&mut out, LEFT - 8.0, sy(t) + 4.0, "end", &compact(t));
        }
    }
    line(&mut out, LEFT, TOP, LEFT, TOP + ph, "axis");
    line(&mut out, LEFT, TOP + ph, LEFT + pw, TOP + ph, "axis");
    for &x in &o.x_lines {
        line(&mut out, sx(x), TOP, sx(x), TOP + ph, "threshold");
    }
    for &y in &o.y_lines {
        line(&mut out, LEFT, sy(y), LEFT + pw, sy(y), "threshold");
    }
    let mut order: Vec<&Point> = points.iter().filter(|p| p.x.is_finite() && p.y.is_finite()).collect();
    order.sort_by_key(|p| p.series < N_SERIES);
    for p in order {
        let _ = write!(
            out,
            "<circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"{}\" fill=\"{}\" fill-opacity=\"0.8\">",
            sx(p.x),
            sy(p.y),
            o.radius,
            series(p.series)
        );
        if !p.title.is_empty() {
            let _ = write!(out, "<title>{}</title>", esc(&p.title));
        }
        out.push_str("</circle>");
    }
    for (x, y, label) in &o.labels {
        let (x, y) = (sx(*x), sy(*y));
        let _ = write!(
            out,
            "<text class=\"onplot\" x=\"{x:.1}\" y=\"{y:.1}\" text-anchor=\"middle\">{}</text>",
            esc(label)
        );
    }
    text(&mut out, LEFT + pw / 2.0, height - 8.0, "middle", o.x_label);
    let y = TOP + ph / 2.0;
    let _ = write!(
        out,
        "<text x=\"14\" y=\"{y:.1}\" text-anchor=\"middle\" transform=\"rotate(-90,14,{y:.1})\">{}</text>",
        esc(o.y_label)
    );
    out + "</svg>"
}

/// Correlation heatmap on −1…1; `None` is drawn as an empty cell.
pub fn heatmap(name: &str, matrix: &[Vec<Option<f64>>], labels: &[&str]) -> String {
    const CELL: f64 = 92.0;
    let left = 120.0;
    let n = labels.len() as f64;
    let mut out = open(left + CELL * n + 8.0, 28.0 + 56.0 * n, name);
    for (i, row_label) in labels.iter().enumerate() {
        let y = 24.0 + 56.0 * i as f64;
        text(&mut out, left - 8.0, y + 32.0, "end", row_label);
        text(&mut out, left + CELL * (i as f64 + 0.5), 16.0, "middle", row_label);
        for (j, col_label) in labels.iter().enumerate() {
            let v = matrix.get(i).and_then(|r| r.get(j)).copied().flatten().filter(|v| v.is_finite());
            let x = left + CELL * j as f64;
            let (fill, shown) = match v {
                Some(v) => {
                    let pole = if v < 0.0 { "--neg" } else { "--pos" };
                    let pct = (v.abs().min(1.0) * 100.0).round();
                    (format!("color-mix(in oklab, var({pole}) {pct}%, var(--mid))"), format!("{v:.2}"))
                }
                None => ("none".into(), "n/a".into()),
            };
            let strong = if v.is_some_and(|v| v.abs() > 0.5) { "onfill" } else { "oncell" };
            let _ = write!(
                out,
                "<rect x=\"{x:.1}\" y=\"{y:.1}\" width=\"{}\" height=\"54\" rx=\"3\" style=\"fill:{fill}\">\
                 <title>{row_label} × {col_label}: {shown}</title></rect>\
                 <text class=\"{strong}\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{shown}</text>",
                CELL - 2.0,
                x + CELL / 2.0 - 1.0,
                y + 32.0
            );
        }
    }
    out + "</svg>"
}

/// 96-channel mutation spectrum in the usual layout: six blocks of 16.
///
/// `fractions` is indexed as 5' base · 24 + substitution · 4 + 3' base.
pub fn sbs96(fractions: &[f64]) -> String {
    if fractions.len() != 96 {
        return String::new();
    }
    const SUBS: [&str; 6] = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"];
    const BASES: [char; 4] = ['A', 'C', 'G', 'T'];
    let (bar, block, h) = (8.0, 144.0, 130.0);
    let max = fractions.iter().copied().fold(1e-9, f64::max);
    let mut out = open(LEFT + block * 6.0, h + 40.0, "96-channel mutation spectrum");
    for t in ticks(0.0, max * 100.0) {
        let y = TOP + h * (1.0 - t / (max * 100.0));
        line(&mut out, LEFT, y, LEFT + block * 6.0, y, "grid");
        text(&mut out, LEFT - 8.0, y + 4.0, "end", &format!("{}%", compact(t)));
    }
    for (sub, name) in SUBS.iter().enumerate() {
        let x0 = LEFT + block * sub as f64;
        for i in 0..16 {
            let (p5, p3) = (i / 4, i % 4);
            let f = fractions[p5 * 24 + sub * 4 + p3];
            let bh = f / max * h;
            let _ = write!(
                out,
                "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"{}\" height=\"{bh:.1}\" fill=\"{}\">\
                 <title>{}[{}]{}: {:.1}%</title></rect>",
                x0 + 1.0 + i as f64 * bar,
                TOP + h - bh,
                bar - 2.0,
                series(sub),
                BASES[p5],
                esc(name),
                BASES[p3],
                f * 100.0
            );
        }
        text(&mut out, x0 + 65.0, TOP + h + 18.0, "middle", name);
    }
    line(&mut out, LEFT, TOP + h, LEFT + block * 6.0, TOP + h, "axis");
    out + "</svg>"
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ticks_are_round_and_inside() {
        assert_eq!(ticks(0.0, 100.0), [0.0, 20.0, 40.0, 60.0, 80.0, 100.0]);
        let t = ticks(-1.3, 2.2);
        assert!(t.iter().all(|v| (-1.3..=2.2).contains(v)) && t.contains(&0.0), "{t:?}");
    }

    #[test]
    fn numbers_are_short() {
        let shown = [0.0, 0.25, 12.0, 100.0, 9500.0, 12_900.0, 4.2e6].map(compact);
        assert_eq!(shown, ["0", "0.25", "12", "100", "9500", "12.9K", "4.2M"]);
        assert_eq!(thousands(1_234_567), "1,234,567");
    }

    #[test]
    fn labels_are_cut_at_characters_and_escaped() {
        assert_eq!(truncate("ğüşiöçığ", 4), "ğüş…");
        let svg = ranked("x", &[("<b>".into(), 1.0)], 0, "");
        assert!(svg.contains("&lt;b&gt;") && !svg.contains("<b>"));
    }

    #[test]
    fn odd_values_do_not_reach_the_markup() {
        let odd = [("a".to_string(), f64::NAN), ("b".to_string(), f64::INFINITY), ("c".to_string(), -1.0)];
        let point = |x| Point { x, y: 1.0, series: 0, title: String::new() };
        let all = [
            columns("t", &odd, 0, "", None),
            columns("t", &[], 0, "", None),
            scatter(&Scatter::default(), &[]),
            scatter(&Scatter::default(), &[point(1.0), point(f64::NAN)]),
            heatmap("t", &[vec![Some(f64::NAN), None], vec![Some(3.0)]], &["a", "b"]),
        ];
        for svg in all {
            assert!(svg.ends_with("</svg>") && !svg.contains("NaN") && !svg.contains("inf"), "{svg}");
        }
    }
}
