use std::sync::{Arc, Mutex};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Phase {
    #[default]
    Starting,
    Primary,
    Modules,
    Integration,
    Done,
}

impl Phase {
    pub fn label(self) -> &'static str {
        match self {
            Phase::Starting => "Starting",
            Phase::Primary => "Reading the input files",
            Phase::Modules => "Additional analyses",
            Phase::Integration => "Integration",
            Phase::Done => "Complete",
        }
    }
}

/// Progress of one input file.
#[derive(Debug, Clone, Copy, Default)]
pub struct Gauge {
    pub pct: f64,
    /// Records per second.
    pub rps: f64,
    /// No such input was given.
    pub skipped: bool,
}

/// State written by the pipeline thread and drawn by the TUI.
#[derive(Debug, Clone, Default)]
pub struct AppState {
    pub phase: Phase,
    pub genomics: Gauge,
    pub transcriptomics: Gauge,
    pub epigenomics: Gauge,
    pub integration_pct: f64,
    /// Newest first.
    pub insights: Vec<String>,
}

impl AppState {
    pub fn push_insight(&mut self, msg: String, max: usize) {
        self.insights.insert(0, msg);
        self.insights.truncate(max);
    }
}

pub type SharedState = Arc<Mutex<AppState>>;
