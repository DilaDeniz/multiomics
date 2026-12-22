pub mod app;
mod widgets;

pub use app::SharedState;

use std::time::{Duration, Instant};

use anyhow::Result;
use crossterm::event::{self, Event, KeyCode, KeyEventKind, KeyModifiers};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Exit {
    Finished,
    /// The user pressed q or Ctrl-C.
    Aborted,
}

/// Draw the progress display until `finished` returns true or the user quits.
pub fn run_tui(state: &SharedState, finished: impl Fn() -> bool) -> Result<Exit> {
    let mut terminal = ratatui::try_init()?;
    let start = Instant::now();
    let mut run = || -> Result<Exit> {
        loop {
            // A panic in the pipeline is reported after the display is gone.
            let snapshot = state.lock().unwrap_or_else(|e| e.into_inner()).clone();
            terminal.draw(|f| widgets::render(f, &snapshot, start.elapsed().as_secs()))?;
            if finished() {
                return Ok(Exit::Finished);
            }
            if event::poll(Duration::from_millis(100))? {
                if let Event::Key(k) = event::read()? {
                    let ctrl_c = k.code == KeyCode::Char('c') && k.modifiers.contains(KeyModifiers::CONTROL);
                    if k.kind == KeyEventKind::Press && (k.code == KeyCode::Char('q') || ctrl_c) {
                        return Ok(Exit::Aborted);
                    }
                }
            }
        }
    };
    let result = run();
    ratatui::restore();
    result
}
