//! Independent Rust implementations of the FITS and raster GCDH papers.
//!
//! This module has no dependency on terminal interfaces or file paths. Input
//! polygons retain their holes. See `docs/algorithms.md` for fidelity limits.

pub mod fits;
pub mod geometry;
pub mod model;
pub mod nfp;
pub mod raster;

pub use model::{CandidateMode, Config, Instance, Method, Piece, Placement, Progress, Solution};

/// Solve a paper-format instance, reporting feasible incumbents as progress.
pub fn solve(
    method: Method,
    instance: &Instance,
    config: &Config,
    progress: &mut dyn FnMut(&Progress),
    cancel: &dyn Fn() -> bool,
) -> anyhow::Result<Solution> {
    instance.validate()?;
    config.validate()?;
    match method {
        Method::Fits => fits::solve(instance, config, progress, cancel),
        Method::Gcdh => raster::solve(instance, config, progress, cancel),
    }
}
