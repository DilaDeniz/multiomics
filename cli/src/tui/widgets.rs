use ratatui::{
    layout::{Constraint, Layout, Rect},
    style::{Color, Modifier, Style, Stylize},
    text::{Line, Span},
    widgets::{Block, Gauge, Paragraph, Wrap},
    Frame,
};

use super::app::{self, AppState};

pub fn render(frame: &mut Frame, state: &AppState, elapsed: u64) {
    let outer = Block::bordered().title(" multiomics ".bold()).border_style(Style::new().fg(Color::Cyan));
    let inner = outer.inner(frame.area());
    frame.render_widget(outer, frame.area());

    let [status, main, hints] =
        Layout::vertical([Constraint::Length(1), Constraint::Min(0), Constraint::Length(1)]).areas(inner);
    let line = Line::from(vec![
        Span::raw(format!(" {:<28}", state.phase.label())),
        Span::raw(clock(elapsed)).fg(Color::DarkGray),
    ]);
    frame.render_widget(line, status);
    let [left, right] = Layout::horizontal([Constraint::Percentage(55), Constraint::Percentage(45)]).areas(main);
    progress(frame, left, state);
    messages(frame, right, state);
    frame.render_widget(Line::from(vec![" q".yellow().bold(), ": abort".fg(Color::DarkGray)]), hints);
}

fn progress(frame: &mut Frame, area: Rect, state: &AppState) {
    let block = Block::bordered().title(" Progress ").border_style(Style::new().fg(Color::DarkGray));
    let rows = Layout::vertical([Constraint::Length(2); 4]).split(block.inner(area));
    frame.render_widget(block, area);
    let integration = app::Gauge { pct: state.integration_pct, ..Default::default() };
    let gauges = [
        ("Genomics", state.genomics, Color::Green),
        ("Transcriptomics", state.transcriptomics, Color::Blue),
        ("Epigenomics", state.epigenomics, Color::Magenta),
        ("Integration", integration, Color::Yellow),
    ];
    for ((name, g, color), row) in gauges.into_iter().zip(rows.iter()) {
        let detail = match g {
            app::Gauge { skipped: true, .. } => "no input".to_string(),
            app::Gauge { rps, .. } if rps > 0.0 => format!("{:.0}%  {rps:.0}/s", g.pct),
            _ => format!("{:.0}%", g.pct),
        };
        let widget = Gauge::default()
            .gauge_style(Style::new().fg(color).add_modifier(Modifier::BOLD))
            .ratio(if g.pct.is_finite() { (g.pct / 100.0).clamp(0.0, 1.0) } else { 0.0 })
            .label(format!("{name:<16}{detail:>18}"));
        frame.render_widget(widget, Rect { height: row.height.min(1), ..*row });
    }
}

fn messages(frame: &mut Frame, area: Rect, state: &AppState) {
    let lines: Vec<Line> = state
        .insights
        .iter()
        .map(|msg| {
            let color = match msg.get(..6) {
                Some("[CRIT]") => Color::Red,
                Some("[WARN]") => Color::Yellow,
                _ => Color::Reset,
            };
            Line::from(msg.as_str()).style(color)
        })
        .collect();
    let block = Block::bordered().title(" Findings ").border_style(Style::new().fg(Color::DarkGray));
    frame.render_widget(Paragraph::new(lines).wrap(Wrap { trim: true }).block(block), area);
}

fn clock(secs: u64) -> String {
    format!("{:02}:{:02}:{:02}", secs / 3600, secs / 60 % 60, secs % 60)
}

#[cfg(test)]
mod tests {
    use super::*;
    use ratatui::{backend::TestBackend, Terminal};

    #[test]
    fn draws_at_any_size() {
        let mut state = AppState::default();
        state.genomics.pct = 40.0;
        state.epigenomics.skipped = true;
        state.push_insight("[WARN] ğüş check".into(), 8);
        for (w, h) in [(100, 20), (30, 5), (1, 1)] {
            let mut t = Terminal::new(TestBackend::new(w, h)).unwrap();
            t.draw(|f| render(f, &state, 61)).unwrap();
            if w == 100 {
                let screen = t.backend().to_string();
                for part in ["40%", "no input", "00:01:01", "check"] {
                    assert!(screen.contains(part), "{screen}");
                }
            }
        }
    }
}
