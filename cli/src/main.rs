mod args;
mod compare;
mod config;
mod context_detect;
mod output;
mod results;
mod runner;
mod tui;

use std::io::IsTerminal;
use std::process::ExitCode;

use anyhow::{Context, Result};
use clap::Parser;

use args::Cli;
use config::{dump_default_config, load_config_onto, preset_config, Config};
use results::Results;

// Faster than the system allocator for many small allocations.
#[global_allocator]
static ALLOC: mimalloc::MiMalloc = mimalloc::MiMalloc;

const PRESETS: &str = "\
Available presets:

  cancer     Somatic mutation analysis (tumor/normal, strict thresholds)
  plant      Plant/agricultural genomics (relaxed Ti/Tv, plant-specific)
  rna-seq    Bulk RNA-seq DE focus (strict padj, high gene count)
  wgbs       Whole-genome bisulfite sequencing (tight CpG island criteria)
  atac       ATAC-seq chromatin accessibility (peak signal tuned)
  clinical   Clinical/translational (conservative, fewer false positives)

Use: multiomics --preset cancer --genomics ...
Combine with --config to override specific fields:
  multiomics --preset cancer --config my_tweaks.toml --genomics ...
";

fn print_presets() {
    println!("{PRESETS}\nCompiled-in optional modalities:");
    for (name, on, what) in [
        ("atac", cfg!(feature = "atac"), "ATAC-seq narrowPeak analysis"),
        ("cnv", cfg!(feature = "cnv"), "copy-number variation from VCF"),
        ("gpu", cfg!(feature = "gpu"), "UMAP on the GPU"),
    ] {
        println!("  [{}] {name:<9} {what}", if on { '+' } else { '-' });
    }
}

fn main() -> ExitCode {
    let cli = Cli::parse();
    if cli.dump_config {
        print!("{}", dump_default_config());
        return ExitCode::SUCCESS;
    }
    if cli.list_presets {
        print_presets();
        return ExitCode::SUCCESS;
    }
    match run(&cli) {
        Ok(None) => ExitCode::from(130),
        Ok(Some(r)) => {
            for f in &r.failures {
                eprintln!("Failed: {f}");
            }
            eprintln!("Output written to '{}'", cli.output.display());
            // The report exists, but not everything that was asked for.
            if r.failures.is_empty() {
                ExitCode::SUCCESS
            } else {
                ExitCode::FAILURE
            }
        }
        Err(e) => {
            eprintln!("Error: {e:#}");
            ExitCode::FAILURE
        }
    }
}

/// Returns `None` when the user aborted.
fn run(cli: &Cli) -> Result<Option<Results>> {
    cli.validate()?;
    let use_tui = !cli.json && !cli.no_tui && std::io::stdout().is_terminal() && std::io::stdin().is_terminal();
    init_logging(cli, use_tui)?;

    // Settings in the file win over the preset.
    let base = cli.preset.map_or_else(Config::default, preset_config);
    let cfg = match &cli.config {
        Some(path) => load_config_onto(path, base)?,
        None => base,
    };
    let ctx = context_detect::detect_sample_context(
        cli.genomics.as_deref(),
        cli.transcriptomics.as_deref(),
        cli.epigenomics.as_deref(),
        cli.atac.as_deref(),
    );
    if !use_tui {
        return runner::run_pipeline(cli, &cfg, None, &ctx).map(Some);
    }

    let state = tui::SharedState::default();
    let pipeline = {
        let (cli, cfg, ctx, state) = (cli.clone(), cfg, ctx, state.clone());
        std::thread::spawn(move || runner::run_pipeline(&cli, &cfg, Some(state), &ctx))
    };
    if tui::run_tui(&state, || pipeline.is_finished())? == tui::Exit::Aborted {
        return Ok(None);
    }
    let result = pipeline.join().unwrap_or_else(|p| {
        let msg = p.downcast_ref::<String>().map(String::as_str).or(p.downcast_ref::<&str>().copied());
        Err(anyhow::anyhow!("internal error: {}", msg.unwrap_or("panic")))
    });
    result.map(Some)
}

/// Log to stderr, or to a file while the TUI owns the terminal.
fn init_logging(cli: &Cli, to_file: bool) -> Result<()> {
    let mut log = env_logger::Builder::from_env(env_logger::Env::default().default_filter_or("info"));
    log.format_timestamp_millis();
    if to_file {
        let path = cli.output.join("multiomics.log");
        std::fs::create_dir_all(&cli.output)
            .with_context(|| format!("Cannot create output directory '{}'", cli.output.display()))?;
        let file =
            std::fs::File::create(&path).with_context(|| format!("Cannot create '{}'", path.display()))?;
        log.target(env_logger::Target::Pipe(Box::new(file)));
    }
    log.init();
    Ok(())
}
