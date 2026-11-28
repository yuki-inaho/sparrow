//! GCDH construction, coordinate descent, guided penalties and strip control.
//!
//! Adapted from the supplied MIT-licensed C++ implementation (2026).

use std::collections::HashMap;
use std::rc::Rc;

use anyhow::{Context, Result, ensure};
use jagua_rs::Instant;
use rand::prelude::SliceRandom;
use rand::rngs::Xoshiro256PlusPlus;
use rand::{RngExt, SeedableRng};
use serde::Serialize;

use super::super::model::{CandidateMode, Config};
use super::nfp::NoFitRaster;
use super::shape::{Interval, RasterShape, merge_intervals};
use super::{Control, Interrupted, LineSearchResult};

const TOLERANCE: f64 = 1e-10;
const MAX_WEIGHT_ENTRIES: usize = 16_000_000;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize)]
pub(super) struct Position {
    pub x: i32,
    pub y: i32,
    pub orientation: usize,
}

#[derive(Clone, Copy, Debug, Serialize)]
pub(super) struct NativeTrace {
    pub iteration: usize,
    pub trial_length: i32,
    pub best_length: i32,
    pub overlap: u64,
    pub elapsed_seconds: f64,
}

#[derive(Debug, Default, Serialize)]
pub(super) struct Counters {
    pub line_searches: u64,
    pub integer_candidates: u64,
    pub evaluated_candidates: u64,
    pub zero_gap_searches: u64,
    pub accepted_moves: u64,
    pub alpha_updates: u64,
    pub cdh_calls: u64,
    pub piece_visits: u64,
    pub capped_cdh_calls: u64,
    pub capped_neighbor_searches: u64,
}

#[derive(Clone)]
struct NfpView {
    nfp: Rc<NoFitRaster>,
    sign: i32,
}

impl NfpView {
    fn penetration(&self, x: i32, y: i32) -> i32 {
        self.nfp.penetration(self.sign * x, self.sign * y)
    }

    fn line(&self, axis: usize, perpendicular: i32) -> &[Interval] {
        self.nfp.line(axis, self.sign * perpendicular)
    }
}

struct Term {
    view: NfpView,
    shift: i32,
    perpendicular: i32,
    weight: f64,
}

struct LocalResult {
    positions: Vec<Position>,
    penalty: u64,
}

pub(super) struct Engine<'a> {
    pub shapes: Vec<RasterShape>,
    pub piece_shapes: Vec<Vec<usize>>,
    pub strip_width: i32,
    pub config: &'a Config,
    control: &'a Control<'a>,
    cache: HashMap<(usize, usize), Rc<NoFitRaster>>,
    pub cache_hits: u64,
    pub counters: Counters,
    random: Xoshiro256PlusPlus,
    pub positions: Vec<Position>,
    pub initial_positions: Vec<Position>,
    pub best_positions: Vec<Position>,
    pub initial_length: i32,
    pub best_length: i32,
    pub area_lower_bound: i32,
    pub trace: Vec<NativeTrace>,
    pub alpha: Vec<f64>,
    pub maximum_alpha: f64,
    pub construction_seconds: f64,
    pub optimization_seconds: f64,
    pub stop_reason: &'static str,
}

impl<'a> Engine<'a> {
    pub fn new(
        shapes: Vec<RasterShape>,
        piece_shapes: Vec<Vec<usize>>,
        strip_width: i32,
        config: &'a Config,
        control: &'a Control<'a>,
    ) -> Result<Self> {
        ensure!(strip_width > 0, "Raster strip width must be positive");
        ensure!(
            !piece_shapes.is_empty(),
            "At least one raster piece is required"
        );
        for (index, variants) in piece_shapes.iter().enumerate() {
            ensure!(
                !variants.is_empty(),
                "Raster piece {index} has no orientations"
            );
            ensure!(
                variants.iter().all(|&id| id < shapes.len()),
                "Raster shape index is invalid"
            );
            ensure!(
                variants.iter().any(|&id| shapes[id].height <= strip_width),
                "Raster piece {index} cannot fit across the strip at any allowed orientation"
            );
        }
        let count = piece_shapes.len();
        let entries = count
            .checked_mul(count)
            .context("Pair weight count overflow")?;
        ensure!(
            entries <= MAX_WEIGHT_ENTRIES,
            "GCDH pair weights exceed {MAX_WEIGHT_ENTRIES} entries; reduce the number of pieces"
        );
        ensure!(
            config.max_sweeps.checked_mul(count).is_some(),
            "Coordinate descent budget overflow"
        );
        let mut alpha = Vec::new();
        alpha
            .try_reserve_exact(entries)
            .context("Cannot allocate GCDH pair weights")?;
        alpha.resize(entries, 1.0);
        Ok(Self {
            shapes,
            piece_shapes,
            strip_width,
            config,
            control,
            cache: HashMap::new(),
            cache_hits: 0,
            counters: Counters::default(),
            random: Xoshiro256PlusPlus::seed_from_u64(config.seed),
            positions: vec![Position::default(); count],
            initial_positions: Vec::new(),
            best_positions: Vec::new(),
            initial_length: 0,
            best_length: 0,
            area_lower_bound: 0,
            trace: Vec::new(),
            alpha,
            maximum_alpha: 1.0,
            construction_seconds: 0.0,
            optimization_seconds: 0.0,
            stop_reason: "iteration_limit",
        })
    }

    pub fn nfp_statistics(&self) -> (usize, usize, usize) {
        (
            self.cache.len(),
            self.cache.values().map(|nfp| nfp.interval_count()).sum(),
            self.cache.values().map(|nfp| nfp.corners().len()).sum(),
        )
    }

    fn shape(&self, piece: usize, orientation: usize) -> &RasterShape {
        &self.shapes[self.piece_shapes[piece][orientation]]
    }

    fn weight(&self, first: usize, second: usize) -> f64 {
        self.alpha[first * self.positions.len() + second]
    }

    fn nfp(&mut self, first: usize, second: usize) -> Result<NfpView> {
        let reverse = first > second;
        let key = (first.min(second), first.max(second));
        let nfp = if let Some(nfp) = self.cache.get(&key) {
            self.cache_hits += 1;
            Rc::clone(nfp)
        } else {
            let nfp = Rc::new(NoFitRaster::with_control(
                &self.shapes[key.0],
                &self.shapes[key.1],
                &|| self.control.check(),
            )?);
            self.cache.insert(key, Rc::clone(&nfp));
            nfp
        };
        Ok(NfpView {
            nfp,
            sign: if reverse { -1 } else { 1 },
        })
    }

    fn pair_penalty(
        &mut self,
        first: usize,
        a: Position,
        second: usize,
        b: Position,
    ) -> Result<i32> {
        let sa = self.shape(first, a.orientation);
        let sb = self.shape(second, b.orientation);
        if a.x + sa.width <= b.x
            || b.x + sb.width <= a.x
            || a.y + sa.height <= b.y
            || b.y + sb.height <= a.y
        {
            return Ok(0);
        }
        Ok(self
            .nfp(
                self.piece_shapes[first][a.orientation],
                self.piece_shapes[second][b.orientation],
            )?
            .penetration(b.x - a.x, b.y - a.y))
    }

    fn own_penalty(&mut self, piece: usize, candidate: Position) -> Result<(f64, u64)> {
        let mut weighted = 0.0;
        let mut unweighted = 0_u64;
        for other in 0..self.positions.len() {
            if other % 64 == 0 {
                self.control.check()?;
            }
            if other == piece {
                continue;
            }
            let penalty = self.pair_penalty(piece, candidate, other, self.positions[other])?;
            weighted += self.weight(piece, other) * f64::from(penalty);
            unweighted += penalty as u64;
        }
        Ok((weighted, unweighted))
    }

    pub fn total_penalty(&mut self) -> Result<u64> {
        let mut total = 0_u64;
        for i in 0..self.positions.len() {
            self.control.check()?;
            for j in i + 1..self.positions.len() {
                total += self.pair_penalty(i, self.positions[i], j, self.positions[j])? as u64;
            }
        }
        Ok(total)
    }

    pub fn line_search(
        &mut self,
        piece: usize,
        candidate: Position,
        length: i32,
        axis: usize,
        mode: CandidateMode,
        export_candidates: bool,
    ) -> Result<LineSearchResult> {
        self.control.check()?;
        ensure!(axis < 2, "axis must be 0 or 1");
        let moving = self.shape(piece, candidate.orientation);
        let (moving_width, moving_height) = (moving.width, moving.height);
        let limit = if axis == 0 {
            length - moving_width
        } else {
            self.strip_width - moving_height
        };
        ensure!(
            limit >= 0,
            "The candidate does not fit in the raster container"
        );
        self.counters.line_searches += 1;
        self.counters.integer_candidates += limit as u64 + 1;
        let mut terms = Vec::new();
        let mut forbidden = Vec::new();
        for other in 0..self.positions.len() {
            if other % 64 == 0 {
                self.control.check()?;
            }
            if other == piece {
                continue;
            }
            let fixed = self.positions[other];
            let fixed_shape = self.shape(other, fixed.orientation);
            if axis == 0
                && (candidate.y + moving_height <= fixed.y
                    || fixed.y + fixed_shape.height <= candidate.y)
            {
                continue;
            }
            if axis == 1
                && (candidate.x + moving_width <= fixed.x
                    || fixed.x + fixed_shape.width <= candidate.x)
            {
                continue;
            }
            let view = self.nfp(
                self.piece_shapes[other][fixed.orientation],
                self.piece_shapes[piece][candidate.orientation],
            )?;
            let perpendicular = if axis == 0 {
                candidate.y - fixed.y
            } else {
                candidate.x - fixed.x
            };
            let shift = if axis == 0 { fixed.x } else { fixed.y };
            let mut intersects_domain = false;
            for interval in view.line(axis, perpendicular) {
                let (lo, hi) = if view.sign == 1 {
                    (shift + interval.lo, shift + interval.hi)
                } else {
                    (shift - interval.hi, shift - interval.lo)
                };
                if hi < 0 || lo > limit {
                    continue;
                }
                forbidden.push(Interval {
                    lo: lo.max(0),
                    hi: hi.min(limit),
                });
                intersects_domain = true;
            }
            if intersects_domain {
                terms.push(Term {
                    view,
                    shift,
                    perpendicular,
                    weight: self.weight(piece, other),
                });
            }
        }
        let forbidden = merge_intervals(forbidden);
        let mut gap = 0;
        for interval in forbidden {
            if gap < interval.lo {
                break;
            }
            gap = gap.max(interval.hi + 1);
        }
        if gap <= limit {
            self.counters.zero_gap_searches += 1;
            return Ok(LineSearchResult {
                coordinate: gap,
                value: 0.0,
                candidates: if export_candidates {
                    vec![gap]
                } else {
                    Vec::new()
                },
                evaluated_candidates: 0,
                integer_candidates: limit as u64 + 1,
            });
        }
        ensure!(
            mode != CandidateMode::Full || (limit as usize) < super::shape::MAX_CELLS,
            "Full-grid line search exceeds {} coordinates; reduce the instance or resolution",
            super::shape::MAX_CELLS
        );
        let mut candidates = match mode {
            CandidateMode::Full => (0..=limit).collect::<Vec<_>>(),
            _ => vec![0, limit],
        };
        if mode != CandidateMode::Full {
            for term in &terms {
                self.control.check()?;
                let mut append = |coordinate| {
                    if 0 <= coordinate && coordinate <= limit {
                        candidates.push(coordinate);
                    }
                };
                for interval in term.view.line(axis, term.perpendicular) {
                    append(term.shift + term.view.sign * interval.lo);
                    append(term.shift + term.view.sign * interval.hi);
                }
                for &corner in term.view.nfp.corner_projections(axis) {
                    let relative = term.view.sign * corner;
                    let occupied = if axis == 0 {
                        term.view.penetration(relative, term.perpendicular) > 0
                    } else {
                        term.view.penetration(term.perpendicular, relative) > 0
                    };
                    if occupied {
                        append(term.shift + relative);
                    }
                }
                if mode == CandidateMode::Exact {
                    for point in term
                        .view
                        .nfp
                        .line_breakpoints(axis, term.view.sign * term.perpendicular)?
                    {
                        append(term.shift + term.view.sign * point);
                    }
                }
            }
            candidates.sort_unstable();
            candidates.dedup();
        }
        let mut best_value = f64::INFINITY;
        let mut best_coordinate = 0;
        for (index, &coordinate) in candidates.iter().enumerate() {
            if index % 64 == 0 {
                self.control.check()?;
            }
            self.counters.evaluated_candidates += 1;
            let value = terms
                .iter()
                .map(|term| {
                    let relative = coordinate - term.shift;
                    let penalty = if axis == 0 {
                        term.view.penetration(relative, term.perpendicular)
                    } else {
                        term.view.penetration(term.perpendicular, relative)
                    };
                    term.weight * f64::from(penalty)
                })
                .sum::<f64>();
            // Candidates are sorted; the first minimizer is the smallest coordinate.
            if value < best_value - TOLERANCE {
                best_value = value;
                best_coordinate = coordinate;
            }
        }
        let evaluated_candidates = candidates.len() as u64;
        Ok(LineSearchResult {
            coordinate: best_coordinate,
            value: best_value,
            candidates: if export_candidates {
                candidates
            } else {
                Vec::new()
            },
            evaluated_candidates,
            integer_candidates: limit as u64 + 1,
        })
    }

    fn neighbor_search(
        &mut self,
        piece: usize,
        orientation: usize,
        length: i32,
    ) -> Result<Position> {
        let previous = self.positions[piece];
        let old = self.shape(piece, previous.orientation);
        let new = self.shape(piece, orientation);
        // Rust and C++ integer division both truncate towards zero here.
        let mut current = Position {
            x: (previous.x + (old.width - new.width) / 2).clamp(0, length - new.width),
            y: (previous.y + (old.height - new.height) / 2).clamp(0, self.strip_width - new.height),
            orientation,
        };
        let mut value = self.own_penalty(piece, current)?.0;
        let mut consecutive_failures = 0;
        for step in 0..self.config.max_axis_passes {
            self.control.check()?;
            let axis = step % 2;
            let result = self.line_search(
                piece,
                current,
                length,
                axis,
                self.config.candidate_mode,
                false,
            )?;
            if result.value < value - TOLERANCE {
                if axis == 0 {
                    current.x = result.coordinate;
                } else {
                    current.y = result.coordinate;
                }
                value = result.value;
                consecutive_failures = 0;
            } else {
                consecutive_failures += 1;
            }
            if value <= TOLERANCE || consecutive_failures == 2 {
                return Ok(current);
            }
        }
        self.counters.capped_neighbor_searches += 1;
        Ok(current)
    }

    fn construct(&mut self) -> Result<()> {
        self.control.check()?;
        let mut order = (0..self.positions.len()).collect::<Vec<_>>();
        for &piece in &order {
            let orientation = self.piece_shapes[piece]
                .iter()
                .position(|&id| self.shapes[id].height <= self.strip_width)
                .context("A raster piece has no fitting orientation")?;
            self.positions[piece].orientation = orientation;
        }
        // Stable ties preserve input order, matching NFDH in the reference.
        order.sort_by_key(|&piece| -self.shape(piece, self.positions[piece].orientation).width);
        let (mut level_x, mut level_width, mut height_used) = (0_i32, 0_i32, 0_i32);
        for &piece in &order {
            self.control.check()?;
            let shape = self.shape(piece, self.positions[piece].orientation);
            let (width, height) = (shape.width, shape.height);
            if height_used + height > self.strip_width {
                level_x = level_x
                    .checked_add(level_width)
                    .context("Initial strip length overflows integer coordinates")?;
                height_used = 0;
                level_width = 0;
            }
            self.positions[piece].x = level_x;
            self.positions[piece].y = height_used;
            height_used += height;
            level_width = level_width.max(width);
        }
        let container_length = level_x
            .checked_add(level_width)
            .context("Initial strip length overflows integer coordinates")?;
        for &piece in &order {
            for _ in 0..self.config.max_axis_passes {
                self.control.check()?;
                let mut moved = false;
                for axis in 0..2 {
                    let result = self.line_search(
                        piece,
                        self.positions[piece],
                        container_length,
                        axis,
                        self.config.candidate_mode,
                        false,
                    )?;
                    let coordinate = if axis == 0 {
                        &mut self.positions[piece].x
                    } else {
                        &mut self.positions[piece].y
                    };
                    if result.value == 0.0 && result.coordinate < *coordinate {
                        *coordinate = result.coordinate;
                        moved = true;
                    }
                }
                if !moved {
                    break;
                }
            }
        }
        self.initial_length = self.bounding_length();
        self.initial_positions = self.positions.clone();
        self.best_positions = self.positions.clone();
        self.best_length = self.initial_length;
        let mut minimum_area = 0_u64;
        let mut minimum_piece_length = 0_i32;
        for &piece in &order {
            let fitting = self.piece_shapes[piece]
                .iter()
                .map(|&id| &self.shapes[id])
                .filter(|shape| shape.height <= self.strip_width)
                .collect::<Vec<_>>();
            let min_area = fitting
                .iter()
                .map(|shape| shape.area)
                .min()
                .context("No fitting raster orientation")?;
            let min_length = fitting
                .iter()
                .map(|shape| shape.width)
                .min()
                .context("No fitting raster orientation")?;
            minimum_area = minimum_area
                .checked_add(min_area)
                .context("Raster total area overflow")?;
            minimum_piece_length = minimum_piece_length.max(min_length);
        }
        let area_length = minimum_area.div_ceil(self.strip_width as u64);
        self.area_lower_bound = minimum_piece_length
            .max(i32::try_from(area_length).context("Raster lower bound overflows coordinates")?);
        ensure!(
            self.total_penalty()? == 0,
            "GCDH construction returned an overlapping layout"
        );
        Ok(())
    }

    fn bounding_length(&self) -> i32 {
        self.positions
            .iter()
            .enumerate()
            .map(|(piece, p)| p.x + self.shape(piece, p.orientation).width)
            .max()
            .unwrap_or(0)
    }

    fn coordinate_descent(&mut self, length: i32) -> Result<LocalResult> {
        self.counters.cdh_calls += 1;
        let mut current_raw = self.total_penalty()?;
        let mut best = LocalResult {
            positions: self.positions.clone(),
            penalty: current_raw,
        };
        if current_raw == 0 {
            return Ok(best);
        }
        let mut active = vec![true; self.positions.len()];
        let visit_limit = self.config.max_sweeps * self.positions.len();
        for _ in 0..visit_limit {
            self.control.check()?;
            let available = active
                .iter()
                .enumerate()
                .filter_map(|(i, &on)| on.then_some(i))
                .collect::<Vec<_>>();
            if available.is_empty() {
                return Ok(best);
            }
            let piece = available[self.random.random_range(0..available.len())];
            self.counters.piece_visits += 1;
            let mut orientations = (0..self.piece_shapes[piece].len()).collect::<Vec<_>>();
            orientations.shuffle(&mut self.random);
            let mut improved = false;
            let old_penalty = self.own_penalty(piece, self.positions[piece])?;
            for orientation in orientations {
                self.control.check()?;
                let shape = self.shape(piece, orientation);
                if shape.width > length || shape.height > self.strip_width {
                    continue;
                }
                let candidate = self.neighbor_search(piece, orientation, length)?;
                let candidate_penalty = self.own_penalty(piece, candidate)?;
                let candidate_raw = current_raw - old_penalty.1 + candidate_penalty.1;
                if candidate_raw < best.penalty {
                    best = LocalResult {
                        positions: self.positions.clone(),
                        penalty: candidate_raw,
                    };
                    best.positions[piece] = candidate;
                    if candidate_raw == 0 {
                        self.positions = best.positions.clone();
                        self.counters.accepted_moves += 1;
                        return Ok(best);
                    }
                }
                if candidate_penalty.0 < old_penalty.0 - TOLERANCE {
                    if self.config.fast_local_search {
                        for (other, is_active) in active.iter_mut().enumerate() {
                            if other == piece {
                                continue;
                            }
                            if self.pair_penalty(
                                piece,
                                self.positions[piece],
                                other,
                                self.positions[other],
                            )? > 0
                                || self.pair_penalty(
                                    piece,
                                    candidate,
                                    other,
                                    self.positions[other],
                                )? > 0
                            {
                                *is_active = true;
                            }
                        }
                    } else {
                        active.fill(true);
                    }
                    self.positions[piece] = candidate;
                    current_raw = candidate_raw;
                    self.counters.accepted_moves += 1;
                    improved = true;
                    break;
                }
            }
            active[piece] = improved;
        }
        self.counters.capped_cdh_calls += 1;
        Ok(best)
    }

    fn guided_local_search(&mut self, length: i32) -> Result<u64> {
        self.alpha.fill(1.0);
        let mut best = LocalResult {
            positions: self.positions.clone(),
            penalty: self.total_penalty()?,
        };
        if best.penalty == 0 {
            return Ok(0);
        }
        let mut stagnant = 0;
        for _ in 0..self.config.max_gls {
            self.control.check()?;
            if stagnant >= self.config.max_stagnation {
                break;
            }
            let local = self.coordinate_descent(length)?;
            if local.penalty < best.penalty {
                best = local;
                stagnant = 0;
            } else {
                stagnant += 1;
            }
            if best.penalty == 0 {
                self.positions = best.positions;
                return Ok(0);
            }
            let mut overlapping = Vec::new();
            let mut maximum = 0;
            for i in 0..self.positions.len() {
                self.control.check()?;
                for j in i + 1..self.positions.len() {
                    let penalty = self.pair_penalty(i, self.positions[i], j, self.positions[j])?;
                    if penalty > 0 {
                        overlapping.push((i, j, penalty));
                        maximum = maximum.max(penalty);
                    }
                }
            }
            if maximum == 0 {
                best = LocalResult {
                    positions: self.positions.clone(),
                    penalty: 0,
                };
                break;
            }
            let count = self.positions.len();
            for (i, j, penalty) in overlapping {
                let updated = self.alpha[i * count + j] + f64::from(penalty) / f64::from(maximum);
                self.alpha[i * count + j] = updated;
                self.alpha[j * count + i] = updated;
                self.maximum_alpha = self.maximum_alpha.max(updated);
            }
            self.counters.alpha_updates += 1;
        }
        self.positions = best.positions;
        Ok(best.penalty)
    }

    fn relocate_protruding(&mut self, length: i32) -> Result<()> {
        for piece in 0..self.positions.len() {
            self.control.check()?;
            let previous = self.positions[piece];
            let current = self.shape(piece, previous.orientation);
            if previous.x + current.width <= length
                && previous.y + current.height <= self.strip_width
            {
                continue;
            }
            let fitting = self.piece_shapes[piece]
                .iter()
                .enumerate()
                .filter_map(|(orientation, &id)| {
                    let shape = &self.shapes[id];
                    (shape.width <= length && shape.height <= self.strip_width)
                        .then_some(orientation)
                })
                .collect::<Vec<_>>();
            ensure!(
                !fitting.is_empty(),
                "Raster lower bound failed to preserve fitting orientations"
            );
            if current.width > length || current.height > self.strip_width {
                self.positions[piece].orientation =
                    fitting[self.random.random_range(0..fitting.len())];
            }
            let shape = self.shape(piece, self.positions[piece].orientation);
            let (max_x, max_y) = (length - shape.width, self.strip_width - shape.height);
            self.positions[piece].x = self.random.random_range(0..=max_x);
            self.positions[piece].y = self.random.random_range(0..=max_y);
        }
        Ok(())
    }

    fn record(
        &mut self,
        iteration: usize,
        length: i32,
        overlap: u64,
        notify: &mut dyn FnMut(&NativeTrace),
    ) {
        let row = NativeTrace {
            iteration,
            trial_length: length,
            best_length: self.best_length,
            overlap,
            elapsed_seconds: self.control.elapsed(),
        };
        self.trace.push(row);
        notify(&row);
    }

    fn shrink(&self) -> i32 {
        self.area_lower_bound.max(
            (self.best_length - 1)
                .min(((1.0 - self.config.r_dec) * f64::from(self.best_length)).floor() as i32),
        )
    }

    fn optimize(&mut self, notify: &mut dyn FnMut(&NativeTrace)) -> Result<()> {
        if self.config.max_outer == 0 {
            self.stop_reason = "construction_only";
            return Ok(());
        }
        if self.best_length <= self.area_lower_bound {
            self.stop_reason = "lower_bound";
            return Ok(());
        }
        self.control.check()?;
        let mut length = self.shrink();
        self.relocate_protruding(length)?;
        for outer in 1..=self.config.max_outer {
            self.control.check()?;
            let penalty = self.guided_local_search(length)?;
            if penalty == 0 {
                self.best_length = length.min(self.bounding_length());
                self.best_positions = self.positions.clone();
            }
            self.record(outer, length, penalty, notify);
            if self.best_length <= self.area_lower_bound {
                self.stop_reason = "lower_bound";
                break;
            }
            if penalty == 0 {
                length = self.shrink();
                self.relocate_protruding(length)?;
            } else {
                let expanded = ((1.0 + self.config.r_inc) * f64::from(length)).floor();
                ensure!(
                    expanded < f64::from(i32::MAX),
                    "Expanded raster strip length overflows coordinates"
                );
                length = (length + 1).max(expanded as i32);
                if length >= self.best_length {
                    length = self.shrink();
                    self.positions = self.best_positions.clone();
                    self.relocate_protruding(length)?;
                }
            }
        }
        Ok(())
    }

    pub fn run(&mut self, notify: &mut dyn FnMut(&NativeTrace)) -> Result<()> {
        let construction = Instant::now();
        // Until construction completes, cancellation is an error: no result is claimed.
        self.construct()?;
        self.construction_seconds = construction.elapsed().as_secs_f64();
        self.record(0, self.initial_length, 0, notify);
        self.control.begin_optimization();
        let optimization = Instant::now();
        if let Err(error) = self.optimize(notify) {
            if let Some(stopped) = error.downcast_ref::<Interrupted>() {
                self.stop_reason = stopped.0;
            } else {
                return Err(error);
            }
        }
        self.optimization_seconds = optimization.elapsed().as_secs_f64();
        self.positions = self.best_positions.clone();
        Ok(())
    }
}
