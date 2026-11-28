//! Raster GCDH with conservative polygon coverage and exact integer geometry.
//!
//! The search follows Umetani and Murakami, arXiv:2104.04525v2, and the supplied
//! MIT-licensed C++ implementation (2026). `exact` adds that implementation's
//! slope-change candidates; it is not a separate method claimed by the paper.
//! Python, C++ and external executables are not required at runtime.

mod engine;
mod nfp;
mod rasterize;
mod shape;

pub use nfp::NoFitRaster;
pub use rasterize::rasterize_piece;
pub use shape::{Interval, RasterShape};

use std::cell::Cell;
use std::collections::HashMap;
use std::fmt;
use std::hash::{DefaultHasher, Hash, Hasher};
use std::time::Duration;

use anyhow::{Context, Result, ensure};
use jagua_rs::Instant;
use serde::Serialize;
use serde_json::json;

use super::geometry::piece_area;
use super::model::{
    CandidateMode, Config, Instance, Method, Piece, Placement, Progress, Solution, TraceEntry,
};
use engine::{Engine, Position};
use rasterize::rasterize_with_control;

#[derive(Debug)]
struct Interrupted(&'static str);

impl fmt::Display for Interrupted {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(formatter, "GCDH interrupted: {}", self.0)
    }
}

impl std::error::Error for Interrupted {}

/// Wall-clock limits begin after constructing an initial feasible layout.
/// Cancellation is also observed during preprocessing and construction.
struct Control<'a> {
    started: Instant,
    optimization_started: Cell<Option<Instant>>,
    limit: Option<Duration>,
    cancel: &'a dyn Fn() -> bool,
}

impl Control<'_> {
    fn check(&self) -> Result<()> {
        if (self.cancel)() {
            return Err(Interrupted("cancelled").into());
        }
        if self
            .optimization_started
            .get()
            .zip(self.limit)
            .is_some_and(|(start, limit)| start.elapsed() >= limit)
        {
            return Err(Interrupted("time_limit").into());
        }
        Ok(())
    }

    fn begin_optimization(&self) {
        self.optimization_started.set(Some(Instant::now()));
    }

    fn elapsed(&self) -> f64 {
        self.started.elapsed().as_secs_f64()
    }
}

/// One coordinate-line minimizer, exposed to compare with independent goldens.
#[derive(Clone, Debug, Serialize)]
pub struct LineSearchResult {
    pub coordinate: i32,
    pub value: f64,
    pub candidates: Vec<i32>,
    pub evaluated_candidates: u64,
    pub integer_candidates: u64,
}

#[derive(Hash, Eq, PartialEq)]
struct GeometryKey {
    exterior: Vec<[u64; 2]>,
    holes: Vec<Vec<[u64; 2]>>,
    angles: Vec<u64>,
}

impl From<&Piece> for GeometryKey {
    fn from(piece: &Piece) -> Self {
        let bits = |ring: &[[f64; 2]]| {
            ring.iter()
                .map(|point| [point[0].to_bits(), point[1].to_bits()])
                .collect()
        };
        Self {
            exterior: bits(&piece.vertices),
            holes: piece.holes.iter().map(|ring| bits(ring)).collect(),
            angles: piece.angles.iter().map(|angle| angle.to_bits()).collect(),
        }
    }
}

struct Prepared {
    shapes: Vec<RasterShape>,
    piece_shapes: Vec<Vec<usize>>,
    piece_angles: Vec<Vec<f64>>,
    width_px: i32,
    vector_area: f64,
}

fn prepare(instance: &Instance, config: &Config, control: &Control<'_>) -> Result<Prepared> {
    let width_px = (instance.width * f64::from(config.resolution) + 1e-10).floor();
    ensure!(
        width_px.is_finite() && width_px >= 1.0 && width_px < f64::from(i32::MAX),
        "Raster strip width must lie between 1 and {} cells",
        i32::MAX - 1
    );
    let mut shapes: Vec<RasterShape> = Vec::new();
    let mut shape_hashes: HashMap<u64, Vec<usize>> = HashMap::new();
    let mut geometry_cache: HashMap<GeometryKey, Vec<(usize, f64)>> = HashMap::new();
    let mut piece_shapes = Vec::with_capacity(instance.pieces.len());
    let mut piece_angles = Vec::with_capacity(instance.pieces.len());
    let mut vector_area = 0.0;
    for piece in &instance.pieces {
        control.check()?;
        vector_area += piece_area(piece)?;
        let key = GeometryKey::from(piece);
        let variants = if let Some(variants) = geometry_cache.get(&key) {
            variants.clone()
        } else {
            let mut variants = Vec::with_capacity(piece.angles.len());
            for &angle in &piece.angles {
                control.check()?;
                let shape =
                    rasterize_with_control(piece, angle, config.resolution, &|| control.check())?;
                let mut hasher = DefaultHasher::new();
                shape.hash(&mut hasher);
                let hash = hasher.finish();
                let existing = shape_hashes
                    .get(&hash)
                    .and_then(|ids| ids.iter().copied().find(|&id| shapes[id] == shape));
                let id = match existing {
                    Some(id) => id,
                    None => {
                        let id = shapes.len();
                        shapes.push(shape);
                        shape_hashes.entry(hash).or_default().push(id);
                        id
                    }
                };
                variants.push((id, angle));
            }
            geometry_cache.insert(key, variants.clone());
            variants
        };
        ensure!(
            variants
                .iter()
                .any(|&(id, _)| shapes[id].height <= width_px as i32),
            "Piece {} cannot fit across the raster strip at any allowed orientation",
            piece.id
        );
        piece_shapes.push(variants.iter().map(|&(id, _)| id).collect());
        piece_angles.push(variants.iter().map(|&(_, angle)| angle).collect());
    }
    ensure!(
        vector_area.is_finite() && vector_area > 0.0,
        "Total polygon area must be finite and positive"
    );
    Ok(Prepared {
        shapes,
        piece_shapes,
        piece_angles,
        width_px: width_px as i32,
        vector_area,
    })
}

/// A controlled line-search entry point for native C++ golden comparisons.
///
/// Masks are y-major; positions and dimensions use integer cell coordinates.
/// Empty weights mean unit weights. A positive weight is required per piece.
#[allow(clippy::too_many_arguments)]
pub fn debug_line_search(
    masks: &[Vec<Vec<u8>>],
    positions: &[[i32; 2]],
    moving: usize,
    length: i32,
    width: i32,
    axis: usize,
    mode: CandidateMode,
    weights: &[f64],
) -> Result<LineSearchResult> {
    ensure!(axis < 2, "axis must be 0 or 1");
    ensure!(
        masks.len() == positions.len() && moving < masks.len(),
        "Masks/positions must match and moving must be valid"
    );
    ensure!(
        length > 0 && width > 0,
        "Raster container dimensions must be positive"
    );
    ensure!(
        weights.is_empty()
            || (weights.len() == masks.len()
                && weights
                    .iter()
                    .all(|weight| weight.is_finite() && *weight > 0.0)),
        "Weights must contain one finite positive value per piece"
    );
    let shapes = masks
        .iter()
        .map(|mask| RasterShape::from_mask(mask))
        .collect::<Result<Vec<_>>>()?;
    for (shape, [x, y]) in shapes.iter().zip(positions) {
        ensure!(
            *x >= 0
                && *y >= 0
                && x.checked_add(shape.width)
                    .is_some_and(|right| right <= length)
                && y.checked_add(shape.height).is_some_and(|top| top <= width),
            "A debug placement is outside its raster container"
        );
    }
    let config = Config::default();
    let control = Control {
        started: Instant::now(),
        optimization_started: Cell::new(None),
        limit: None,
        cancel: &|| false,
    };
    let piece_shapes = (0..shapes.len()).map(|i| vec![i]).collect();
    let mut engine = Engine::new(shapes, piece_shapes, width, &config, &control)?;
    let count = positions.len();
    for (index, &[x, y]) in positions.iter().enumerate() {
        engine.positions[index] = Position {
            x,
            y,
            orientation: 0,
        };
        if !weights.is_empty() {
            engine.alpha[moving * count + index] = weights[index];
            engine.alpha[index * count + moving] = weights[index];
        }
    }
    engine.line_search(moving, engine.positions[moving], length, axis, mode, true)
}

/// Solve the supplied polygon instance on a conservative integer raster.
///
/// A requested time limit covers optimization after the feasible construction.
/// Cancellation during preprocessing/construction returns an error. Once the
/// construction exists, interruption returns that or a better feasible result.
pub fn solve(
    instance: &Instance,
    config: &Config,
    progress: &mut dyn FnMut(&Progress),
    cancel: &dyn Fn() -> bool,
) -> Result<Solution> {
    let control = Control {
        started: Instant::now(),
        optimization_started: Cell::new(None),
        limit: config.time_limit,
        cancel,
    };
    control.check()?;
    instance.validate()?;
    config.validate()?;
    let prepared = prepare(instance, config, &control)?;
    let resolution = f64::from(config.resolution);
    let mut engine = Engine::new(
        prepared.shapes,
        prepared.piece_shapes,
        prepared.width_px,
        config,
        &control,
    )?;
    let preparation_seconds = control.elapsed();
    let searching = Instant::now();
    engine.run(&mut |entry| {
        let length = f64::from(entry.best_length) / resolution;
        progress(&Progress {
            method: Method::Gcdh,
            iteration: entry.iteration,
            length,
            density: prepared.vector_area / (instance.width * length),
            elapsed_seconds: entry.elapsed_seconds,
        });
    })?;
    let search_seconds = searching.elapsed().as_secs_f64();
    let length = f64::from(engine.best_length) / resolution;
    let decode = |positions: &[Position]| {
        positions
            .iter()
            .enumerate()
            .map(|(piece, p)| Placement {
                x: f64::from(p.x) / resolution,
                y: f64::from(p.y) / resolution,
                angle: prepared.piece_angles[piece][p.orientation],
            })
            .collect::<Vec<_>>()
    };
    let positions = decode(&engine.best_positions);
    let initial_positions = decode(&engine.initial_positions);
    let raster_area: u64 = engine
        .best_positions
        .iter()
        .enumerate()
        .map(|(piece, position)| {
            engine.shapes[engine.piece_shapes[piece][position.orientation]].area
        })
        .sum();
    let (nfp_builds, nfp_intervals, fast_corners) = engine.nfp_statistics();
    let raster_shapes = engine.shapes.iter().map(|shape| json!({
        "width": shape.width, "height": shape.height, "area": shape.area,
        "rows": shape.rows.iter().map(|row| row.iter().map(|r| [r.lo,r.hi]).collect::<Vec<_>>()).collect::<Vec<_>>(),
    })).collect::<Vec<_>>();
    let raster_positions = engine.best_positions.iter().enumerate().map(|(piece, p)| {
        json!({"x":p.x,"y":p.y,"shape":engine.piece_shapes[piece][p.orientation],"orientation":p.orientation})
    }).collect::<Vec<_>>();
    let diagnostics = json!({
        "backend":"rust", "candidate_mode":config.candidate_mode,
        "rasterization":"open-cell robust boundary predicates and parity scanlines; no Boolean overlay quantization",
        "rng":"rand Xoshiro256PlusPlus; C++ shuffle trajectories are not reproduced",
        "resolution":config.resolution, "width_px":prepared.width_px,
        "length_px":engine.best_length, "area_lower_bound_px":engine.area_lower_bound,
        "raster_density":raster_area as f64 / (f64::from(prepared.width_px) * f64::from(engine.best_length)),
        "raster_area_inflation":raster_area as f64 / (resolution * resolution * prepared.vector_area) - 1.0,
        "construction_seconds":engine.construction_seconds,"optimization_seconds":engine.optimization_seconds,
        "stop_reason":engine.stop_reason, "unique_masks":engine.shapes.len(),
        "nfp_builds":nfp_builds,"nfp_cache_hits":engine.cache_hits,
        "nfp_scanline_intervals":nfp_intervals,"fast_corners":fast_corners,
        "maximum_alpha":engine.maximum_alpha,"counters":engine.counters,
        "raster_positions":raster_positions,"raster_shapes":raster_shapes,"trace_px":engine.trace,
    });
    Ok(Solution {
        method: Method::Gcdh,
        positions,
        initial_positions,
        length,
        initial_length: f64::from(engine.initial_length) / resolution,
        lower_bound: f64::from(engine.area_lower_bound) / resolution,
        density: prepared.vector_area / (instance.width * length),
        elapsed_seconds: control.elapsed(),
        preparation_seconds,
        search_seconds,
        trace: engine
            .trace
            .iter()
            .map(|entry| TraceEntry {
                iteration: entry.iteration,
                trial_length: f64::from(entry.trial_length) / resolution,
                best_length: f64::from(entry.best_length) / resolution,
                overlap: entry.overlap as f64 / resolution,
                elapsed_seconds: entry.elapsed_seconds,
                feasible: entry.overlap == 0,
            })
            .collect(),
        diagnostics,
    })
}
