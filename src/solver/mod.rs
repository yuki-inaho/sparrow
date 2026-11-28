//! A single application boundary for all supported packing algorithms.
//!
//! Frontends choose an algorithm here; the original Sparrow optimizer remains
//! unchanged. The paper implementations also work directly without jagua I/O.

pub mod adapter;
mod export;

use crate::config::{DEFAULT_SPARROW_CONFIG, SparrowConfig};
use crate::paper::{self, CandidateMode, Method};
use crate::util::io::ExtSPOutput;
use crate::util::listener::{
    OptimizationPhase, ReportType, SeparationProgress, SeparationResult, SolutionListener,
};
use crate::util::terminator::Terminator;
use anyhow::{Result, ensure};
pub use export::{safe_name, write_result};
use jagua_rs::Instant;
use jagua_rs::io::import::Importer;
use jagua_rs::probs::spp::entities::SPSolution;
use jagua_rs::probs::spp::io::ext_repr::{ExtSPInstance, ExtSPSolution};
use rand::SeedableRng;
use rand::rngs::Xoshiro256PlusPlus;
use serde::{Deserialize, Serialize};
use std::fmt;
use std::str::FromStr;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Algorithm {
    #[default]
    Sparrow,
    Fits,
    Gcdh,
}

impl fmt::Display for Algorithm {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Sparrow => "sparrow",
            Self::Fits => "fits",
            Self::Gcdh => "gcdh",
        })
    }
}

impl FromStr for Algorithm {
    type Err = String;
    fn from_str(s: &str) -> std::result::Result<Self, Self::Err> {
        match s {
            "sparrow" => Ok(Self::Sparrow),
            "fits" => Ok(Self::Fits),
            "gcdh" => Ok(Self::Gcdh),
            _ => Err(format!(
                "unknown algorithm '{s}'; expected sparrow, fits or gcdh"
            )),
        }
    }
}

#[derive(Clone, Debug)]
pub struct SolverConfig {
    pub algorithm: Algorithm,
    pub sparrow: SparrowConfig,
    pub paper: paper::Config,
}

impl Default for SolverConfig {
    fn default() -> Self {
        Self {
            algorithm: Algorithm::Sparrow,
            sparrow: DEFAULT_SPARROW_CONFIG,
            paper: paper::Config::default(),
        }
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct RunMetrics {
    pub algorithm: Algorithm,
    pub seed: u64,
    pub workers: usize,
    pub candidate_mode: Option<CandidateMode>,
    pub resolution: Option<u32>,
    pub preparation_seconds: f64,
    /// Includes initial construction and subsequent optimization.
    pub search_seconds: f64,
    pub construction_seconds: f64,
    pub optimization_seconds: f64,
    /// Solver invocation only; file reading and writing are measured by callers.
    pub elapsed_seconds: f64,
    pub length: f64,
    pub density: f64,
    /// Effective settings, recorded separately from measured outcomes.
    pub configuration: serde_json::Value,
}

pub struct RunResult {
    pub output: ExtSPOutput,
    pub metrics: RunMetrics,
    pub paper_result: Option<paper::Solution>,
}

/// Execute one selected backend. Unsupported paper-model features are errors,
/// never silently discarded. Warm starts remain supported by Sparrow.
pub fn solve(
    ext_instance: &ExtSPInstance,
    initial: Option<&ExtSPSolution>,
    config: &SolverConfig,
    listener: &mut impl SolutionListener,
    terminator: &mut impl Terminator,
) -> Result<RunResult> {
    let started = Instant::now();
    match config.algorithm {
        Algorithm::Sparrow => {
            solve_sparrow(ext_instance, initial, config, listener, terminator, started)
        }
        Algorithm::Fits | Algorithm::Gcdh => {
            ensure!(
                initial.is_none(),
                "FITS/GCDH warm starts are not supported; provide an instance without a solution"
            );
            let input = adapter::to_paper_instance(ext_instance)?;
            let method = match config.algorithm {
                Algorithm::Fits => Method::Fits,
                _ => Method::Gcdh,
            };
            let result = paper::solve(
                method,
                &input,
                &config.paper,
                &mut |progress| listener.report_paper_progress(progress),
                &|| terminator.kill(),
            )?;
            let checked =
                paper::geometry::validate_layout(&input, &result.positions, result.length, 1e-7)?;
            ensure!(
                checked.valid,
                "paper solver returned invalid geometry (maximum overlap {}, outside area {})",
                checked.maximum_overlap_area,
                checked.total_outside_area
            );
            let mut solution = adapter::export_paper(ext_instance, &input, &result)?;
            let construction = result
                .diagnostics
                .get("construction_seconds")
                .and_then(serde_json::Value::as_f64)
                .unwrap_or(0.0);
            let metrics = RunMetrics {
                algorithm: config.algorithm,
                seed: config.paper.seed,
                workers: 1,
                candidate_mode: (method == Method::Gcdh).then_some(config.paper.candidate_mode),
                resolution: (method == Method::Gcdh).then_some(config.paper.resolution),
                preparation_seconds: result.preparation_seconds,
                search_seconds: result.search_seconds,
                construction_seconds: construction,
                optimization_seconds: result.search_seconds - construction,
                elapsed_seconds: started.elapsed().as_secs_f64(),
                length: result.length,
                density: result.density,
                configuration: serde_json::to_value(&config.paper)?,
            };
            solution.run_time_sec = metrics.elapsed_seconds.floor() as u64;
            Ok(RunResult {
                output: ExtSPOutput {
                    instance: ext_instance.clone(),
                    solution,
                },
                metrics,
                paper_result: Some(result),
            })
        }
    }
}

fn solve_sparrow(
    ext_instance: &ExtSPInstance,
    initial: Option<&ExtSPSolution>,
    config: &SolverConfig,
    listener: &mut impl SolutionListener,
    terminator: &mut impl Terminator,
    started: Instant,
) -> Result<RunResult> {
    let cfg = &config.sparrow;
    let importer = Importer::new(
        cfg.cde_config,
        cfg.poly_simpl_tolerance,
        cfg.narrow_concavity_cutoff_ratio,
    );
    let instance = jagua_rs::probs::spp::io::import_instance(&importer, ext_instance)?;
    let initial = initial
        .map(|value| jagua_rs::probs::spp::io::import_solution(&instance, value))
        .transpose()?;
    let preparation_seconds = started.elapsed().as_secs_f64();
    let seed = cfg.rng_seed.map(|s| s as u64).unwrap_or_else(rand::random);
    let search_started = Instant::now();
    let mut timed_listener = TimedListener {
        inner: listener,
        search_started,
        construction_seconds: None,
    };
    let solution = crate::optimizer::optimize(
        instance,
        Xoshiro256PlusPlus::seed_from_u64(seed),
        &mut timed_listener,
        terminator,
        &cfg.expl_cfg,
        &cfg.cmpr_cfg,
        initial.as_ref(),
    )?;
    let search_seconds = search_started.elapsed().as_secs_f64();
    let construction_seconds = timed_listener
        .construction_seconds
        .unwrap_or(search_seconds);
    let metrics = RunMetrics {
        algorithm: Algorithm::Sparrow,
        seed,
        workers: cfg.expl_cfg.separator_config.n_workers,
        candidate_mode: None,
        resolution: None,
        preparation_seconds,
        search_seconds,
        construction_seconds,
        optimization_seconds: search_seconds - construction_seconds,
        elapsed_seconds: started.elapsed().as_secs_f64(),
        length: f64::from(solution.strip_width()),
        density: f64::from(solution.density()),
        configuration: serde_json::json!({
            "exploration_seconds": cfg.expl_cfg.time_limit.as_secs_f64(),
            "compression_seconds": cfg.cmpr_cfg.time_limit.as_secs_f64(),
            "exploration_workers":cfg.expl_cfg.separator_config.n_workers,
            "compression_workers":cfg.cmpr_cfg.separator_config.n_workers,
            "poly_simpl_tolerance":cfg.poly_simpl_tolerance,
            "narrow_concavity_cutoff_ratio":cfg.narrow_concavity_cutoff_ratio,
        }),
    };
    let mut exported = jagua_rs::probs::spp::io::export(&solution, *crate::EPOCH);
    exported.run_time_sec = metrics.elapsed_seconds.floor() as u64;
    Ok(RunResult {
        output: ExtSPOutput {
            instance: ext_instance.clone(),
            solution: exported,
        },
        metrics,
        paper_result: None,
    })
}

struct TimedListener<'a, L> {
    inner: &'a mut L,
    search_started: Instant,
    construction_seconds: Option<f64>,
}

impl<L: SolutionListener> SolutionListener for TimedListener<'_, L> {
    fn report(&mut self, kind: ReportType, solution: &SPSolution) {
        self.inner.report(kind, solution);
    }
    fn report_phase(&mut self, phase: OptimizationPhase) {
        self.construction_seconds
            .get_or_insert_with(|| self.search_started.elapsed().as_secs_f64());
        self.inner.report_phase(phase);
    }
    fn report_separation_progress(&mut self, value: SeparationProgress) {
        self.inner.report_separation_progress(value);
    }
    fn report_separation_result(&mut self, value: SeparationResult) {
        self.inner.report_separation_result(value);
    }
    fn report_compression_progress(&mut self, value: f32) {
        self.inner.report_compression_progress(value);
    }
}
