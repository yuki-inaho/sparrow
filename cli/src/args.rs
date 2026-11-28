//! Shared command-line parsing and configuration for plain and terminal UIs.

use anyhow::{Result, bail, ensure};
use clap::Parser;
use sparrow::config::ShrinkDecayStrategy;
use sparrow::consts::{
    DEFAULT_COMPRESS_TIME_RATIO, DEFAULT_EXPLORE_TIME_RATIO, DEFAULT_FAIL_DECAY_RATIO_CMPR,
    DEFAULT_MAX_CONSEQ_FAILS_EXPL,
};
use sparrow::paper::CandidateMode;
use sparrow::solver::{Algorithm, SolverConfig};
use std::num::{NonZeroU32, NonZeroUsize};
use std::path::PathBuf;
use std::time::Duration;

#[derive(Parser)]
#[command(about = "Solve irregular strip packing with Sparrow, FITS or GCDH")]
pub struct MainCli {
    #[arg(
        short = 'i',
        long,
        help = "Input JSON instance, or Sparrow solution for warm starting"
    )]
    pub input: String,

    #[arg(
        long,
        default_value = "sparrow",
        help = "Algorithm: sparrow, fits or gcdh"
    )]
    pub algorithm: Algorithm,

    #[arg(long, help = "GCDH line-search candidates: paper, exact or full")]
    pub candidate_mode: Option<CandidateMode>,

    #[arg(
        long,
        help = "GCDH raster cells per input length unit (positive integer)"
    )]
    pub resolution: Option<NonZeroU32>,

    #[arg(
        long,
        help = "FITS/GCDH outer iterations; zero exports the initial packing"
    )]
    pub max_outer: Option<usize>,

    #[arg(long, help = "FITS/GCDH guided local search calls per outer iteration")]
    pub max_gls: Option<NonZeroUsize>,

    #[arg(long, help = "FITS/GCDH coordinate-descent sweeps per local search")]
    pub max_sweeps: Option<NonZeroUsize>,

    #[arg(long, help = "FITS/GCDH axis passes per position search (at least 2)")]
    pub max_axis_passes: Option<usize>,

    #[arg(
        long,
        default_value = "output",
        help = "Directory for JSON, SVG, metrics and logs"
    )]
    pub output_dir: PathBuf,

    #[arg(
        long,
        help = "Choose algorithm and GCDH mode interactively (requires --features tui)"
    )]
    pub select: bool,

    #[arg(short = 't', long, conflicts_with_all = &["exploration", "compression"], help = "Search time limit in seconds (default 600)")]
    pub global_time: Option<u64>,

    #[arg(
        short = 'e',
        long,
        requires = "compression",
        help = "Sparrow exploration seconds; added to -c for FITS/GCDH"
    )]
    pub exploration: Option<u64>,

    #[arg(
        short = 'c',
        long,
        requires = "exploration",
        help = "Sparrow compression seconds; added to -e for FITS/GCDH"
    )]
    pub compression: Option<u64>,

    #[arg(
        short = 'x',
        long,
        help = "Enable Sparrow's failure-based early termination"
    )]
    pub early_termination: bool,

    #[arg(short = 's', long, help = "Fixed random number generator seed")]
    pub rng_seed: Option<u64>,

    #[arg(long, help = "Sparrow separator workers; FITS/GCDH require 1")]
    pub workers: Option<NonZeroUsize>,
}

impl MainCli {
    /// Validate algorithm-specific options after any interactive selection.
    /// Explicitly supplied settings are never silently ignored.
    pub fn validate(&self) -> Result<()> {
        if self.select && !cfg!(feature = "tui") {
            bail!(
                "--select requires a terminal UI build; enable --features tui, or use --algorithm directly"
            );
        }
        match self.algorithm {
            Algorithm::Sparrow => {
                ensure!(
                    self.candidate_mode.is_none()
                        && self.resolution.is_none()
                        && self.max_outer.is_none()
                        && self.max_gls.is_none()
                        && self.max_sweeps.is_none()
                        && self.max_axis_passes.is_none(),
                    "paper solver options require --algorithm fits or gcdh; --candidate-mode and --resolution require gcdh"
                );
            }
            Algorithm::Fits | Algorithm::Gcdh => {
                ensure!(
                    self.workers.is_none_or(|workers| workers.get() == 1),
                    "FITS/GCDH are single-worker solvers; use --workers 1"
                );
                ensure!(
                    !self.early_termination,
                    "--early-termination is specific to Sparrow; FITS/GCDH use iteration budgets and --global-time"
                );
                if matches!(self.algorithm, Algorithm::Fits) {
                    ensure!(
                        self.candidate_mode.is_none() && self.resolution.is_none(),
                        "--candidate-mode and --resolution are only supported by --algorithm gcdh"
                    );
                }
            }
        }
        ensure!(
            self.max_axis_passes.is_none_or(|passes| passes >= 2),
            "--max-axis-passes must be at least 2"
        );
        ensure!(
            !self.output_dir.as_os_str().is_empty(),
            "--output-dir must not be empty"
        );
        Ok(())
    }

    /// Build the same solver configuration for both front ends.
    pub fn configure(&self) -> Result<SolverConfig> {
        self.validate()?;
        let mut config = SolverConfig {
            algorithm: self.algorithm,
            ..Default::default()
        };
        let (exploration, compression) =
            match (self.global_time, self.exploration, self.compression) {
                (Some(total), None, None) => split_time(total),
                (None, Some(exploration), Some(compression)) => (
                    Duration::from_secs(exploration),
                    Duration::from_secs(compression),
                ),
                (None, None, None) => split_time(600),
                _ => bail!("invalid combination of time-limit arguments"),
            };
        config.sparrow.expl_cfg.time_limit = exploration;
        config.sparrow.cmpr_cfg.time_limit = compression;
        config.paper.time_limit = Some(
            match (self.global_time, self.exploration, self.compression) {
                (Some(total), _, _) => Duration::from_secs(total),
                (None, Some(_), Some(_)) => exploration
                    .checked_add(compression)
                    .ok_or_else(|| anyhow::anyhow!("combined time limit is too large"))?,
                _ => Duration::from_secs(600),
            },
        );
        if self.early_termination {
            config.sparrow.expl_cfg.max_conseq_failed_attempts =
                Some(DEFAULT_MAX_CONSEQ_FAILS_EXPL);
            config.sparrow.cmpr_cfg.shrink_decay =
                ShrinkDecayStrategy::FailureBased(DEFAULT_FAIL_DECAY_RATIO_CMPR);
        }
        if let Some(seed) = self.rng_seed {
            config.paper.seed = seed;
            config.sparrow.rng_seed = Some(usize::try_from(seed).map_err(|_| {
                anyhow::anyhow!("seed exceeds the supported range on this platform")
            })?);
        }
        if let Some(workers) = self.workers {
            config.sparrow.expl_cfg.separator_config.n_workers = workers.get();
            config.sparrow.cmpr_cfg.separator_config.n_workers = workers.get();
        }
        if let Some(value) = self.candidate_mode {
            config.paper.candidate_mode = value;
        }
        if let Some(value) = self.resolution {
            config.paper.resolution = value.get();
        }
        if let Some(value) = self.max_outer {
            config.paper.max_outer = value;
        }
        if let Some(value) = self.max_gls {
            config.paper.max_gls = value.get();
        }
        if let Some(value) = self.max_sweeps {
            config.paper.max_sweeps = value.get();
        }
        if let Some(value) = self.max_axis_passes {
            config.paper.max_axis_passes = value;
        }
        if !matches!(config.algorithm, Algorithm::Sparrow) {
            config.paper.validate()?;
        }
        Ok(config)
    }
}

fn split_time(seconds: u64) -> (Duration, Duration) {
    let total = Duration::from_secs(seconds);
    // Keep the original phase ratios for compatibility with Sparrow's CLI.
    (
        total.mul_f32(DEFAULT_EXPLORE_TIME_RATIO),
        total.mul_f32(DEFAULT_COMPRESS_TIME_RATIO),
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn parse(extra: &[&str]) -> MainCli {
        let mut arguments = vec!["sparrow", "-i", "example.json"];
        arguments.extend_from_slice(extra);
        MainCli::try_parse_from(arguments).unwrap()
    }

    #[test]
    fn parses_each_algorithm_and_shared_output_directory() {
        for algorithm in ["sparrow", "fits", "gcdh"] {
            assert!(
                MainCli::try_parse_from([
                    "sparrow",
                    "-i",
                    "example.json",
                    "--algorithm",
                    algorithm,
                    "--output-dir",
                    "results",
                ])
                .is_ok(),
                "algorithm {algorithm} must be selectable"
            );
        }
    }

    #[test]
    fn parses_gcdh_candidate_modes_and_iteration_budgets() {
        for mode in ["paper", "exact", "full"] {
            let args = parse(&[
                "--algorithm",
                "gcdh",
                "--candidate-mode",
                mode,
                "--resolution",
                "4",
                "--max-outer",
                "2",
                "--max-gls",
                "3",
                "--max-sweeps",
                "4",
                "--max-axis-passes",
                "5",
            ]);
            let config = args.configure().unwrap();
            assert_eq!(config.paper.candidate_mode.to_string(), mode);
            assert_eq!(
                (
                    config.paper.resolution,
                    config.paper.max_outer,
                    config.paper.max_gls,
                    config.paper.max_sweeps,
                    config.paper.max_axis_passes
                ),
                (4, 2, 3, 4, 5)
            );
        }
    }

    #[test]
    fn keeps_sparrow_as_default() {
        let config = parse(&[]).configure().unwrap();
        assert!(matches!(config.algorithm, Algorithm::Sparrow));
    }

    #[test]
    fn rejects_options_that_the_selected_algorithm_would_ignore() {
        for options in [
            vec!["--max-outer", "4"],
            vec!["--candidate-mode", "paper"],
            vec!["--algorithm", "fits", "--resolution", "4"],
            vec!["--algorithm", "fits", "--candidate-mode", "full"],
            vec!["--algorithm", "gcdh", "--workers", "2"],
            vec!["--algorithm", "fits", "--early-termination"],
            vec!["--algorithm", "gcdh", "--max-axis-passes", "1"],
        ] {
            assert!(
                parse(&options).configure().is_err(),
                "must reject {options:?}"
            );
        }
    }

    #[test]
    fn rejects_unknown_modes_zero_resolution_and_missing_phase_limit() {
        for options in [
            vec!["--algorithm", "unknown"],
            vec!["--candidate-mode", "unknown"],
            vec!["--resolution", "0"],
            vec!["--max-gls", "0"],
            vec!["--max-sweeps", "0"],
            vec!["--workers", "0"],
            vec!["--exploration", "5"],
            vec![
                "--global-time",
                "5",
                "--exploration",
                "3",
                "--compression",
                "2",
            ],
        ] {
            let mut arguments = vec!["sparrow", "-i", "example.json"];
            arguments.extend_from_slice(&options);
            assert!(
                MainCli::try_parse_from(arguments).is_err(),
                "must reject {options:?}"
            );
        }
    }

    #[test]
    fn passes_seed_and_total_time_to_paper_solver() {
        let config = parse(&[
            "--algorithm",
            "fits",
            "--rng-seed",
            "42",
            "--exploration",
            "3",
            "--compression",
            "2",
            "--workers",
            "1",
            "--max-outer",
            "0",
        ])
        .configure()
        .unwrap();
        assert_eq!(config.paper.seed, 42);
        assert_eq!(config.paper.time_limit, Some(Duration::from_secs(5)));
        assert_eq!(config.paper.max_outer, 0);
    }

    #[cfg(not(feature = "tui"))]
    #[test]
    fn explains_selection_requires_tui_feature() {
        assert!(
            parse(&["--select"])
                .validate()
                .unwrap_err()
                .to_string()
                .contains("--features tui")
        );
    }
}
