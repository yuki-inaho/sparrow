//! Continuous FITS: construction, active coordinate neighborhoods, guided local
//! search, and variable strip length. The supplied C++ implementation is the
//! behavioral reference; geometry, RNG portability, and timing are documented
//! in `docs/algorithms.md`.

use super::geometry::{Variant, rotated_piece, validate_layout};
use super::model::{Config, Instance, Method, Placement, Progress, Solution, TraceEntry};
use super::nfp::{EPS, IMPROVE_EPS, Nfp, Obstacle, minimize_line, minkowski_nfp};
use anyhow::{Context, Result, ensure};
use geo::{Area, Polygon};
use jagua_rs::Instant;
use rand::rngs::Xoshiro256PlusPlus;
use rand::seq::SliceRandom;
use rand::{RngExt, SeedableRng};
use std::cell::{Cell, RefCell};
use std::collections::HashMap;
use std::rc::Rc;

#[derive(Clone, Copy, Debug, Default)]
struct Position {
    x: f64,
    y: f64,
    orientation: usize,
}

#[derive(Clone, Copy)]
struct Choice {
    shape: usize,
    offset: [f64; 2],
    angle: f64,
}

#[derive(Default)]
struct Statistics {
    line_searches: Cell<usize>,
    line_events: Cell<usize>,
    penalty_evaluations: Cell<usize>,
    local_searches: usize,
    neighbor_visits: usize,
    accepted_moves: usize,
    gls_calls: usize,
    weight_updates: usize,
    axis_budget_hits: usize,
    sweep_budget_hits: usize,
    max_weight: f64,
}

fn bump(cell: &Cell<usize>, amount: usize) {
    cell.set(cell.get() + amount);
}

/// Stable cyclic ring keys deduplicate rotations and repeated physical copies.
/// Holes remain distinct rings; only starting vertex and winding are normalized.
fn geometry_key(polygon: &Polygon<f64>) -> Vec<u64> {
    let ring_key = |ring: &geo::LineString<f64>| {
        let mut points = ring
            .0
            .iter()
            .map(|p| {
                let bits = |x: f64| if x == 0.0 { 0 } else { x.to_bits() };
                [bits(p.x), bits(p.y)]
            })
            .collect::<Vec<_>>();
        if points.len() > 1 && points.first() == points.last() {
            points.pop();
        }
        let mut candidates = Vec::new();
        for reverse in [false, true] {
            let sequence = if reverse {
                points.iter().rev().copied().collect::<Vec<_>>()
            } else {
                points.clone()
            };
            if let Some(minimum) = sequence.iter().min() {
                for (i, _) in sequence.iter().enumerate().filter(|(_, p)| *p == minimum) {
                    candidates.push(
                        sequence[i..]
                            .iter()
                            .chain(&sequence[..i])
                            .flat_map(|p| *p)
                            .collect::<Vec<_>>(),
                    );
                }
            }
        }
        candidates.into_iter().min().unwrap_or_default()
    };
    let exterior = ring_key(polygon.exterior());
    let mut holes = polygon.interiors().iter().map(ring_key).collect::<Vec<_>>();
    holes.sort();
    let mut key = vec![exterior.len() as u64];
    key.extend(exterior);
    for hole in holes {
        key.push(hole.len() as u64);
        key.extend(hole);
    }
    key
}

struct Prepared {
    width: f64,
    shapes: Vec<Variant>,
    choices: Vec<Vec<Choice>>,
    areas: Vec<f64>,
    cache: RefCell<HashMap<(usize, usize), Rc<Nfp>>>,
    self_reflections: RefCell<HashMap<usize, Rc<Nfp>>>,
    nfp_builds: Cell<usize>,
    nfp_hits: Cell<usize>,
    nfp_seconds: Cell<f64>,
    maximum_cover: Cell<f64>,
}

impl Prepared {
    fn new(instance: &Instance, cancel: &dyn Fn() -> bool) -> Result<Self> {
        let mut shapes = Vec::new();
        let mut lookup = HashMap::new();
        let mut choices = Vec::with_capacity(instance.pieces.len());
        let mut areas = Vec::with_capacity(instance.pieces.len());
        for piece in &instance.pieces {
            ensure!(
                !cancel(),
                "FITS cancelled before an initial feasible solution was available"
            );
            let mut given = Vec::new();
            let mut canonical_angles = Vec::new();
            for &angle in &piece.angles {
                let canonical = angle.rem_euclid(360.0);
                if canonical_angles.contains(&canonical) {
                    continue;
                }
                canonical_angles.push(canonical);
                let variant = rotated_piece(piece, angle, 1.0)?;
                if variant.dimensions[1] > instance.width + EPS {
                    continue;
                }
                let key = geometry_key(&variant.polygon);
                let index = match lookup.get(&key) {
                    Some(&index) => index,
                    None => {
                        let index = shapes.len();
                        lookup.insert(key, index);
                        shapes.push(variant.clone());
                        index
                    }
                };
                given.push(Choice {
                    shape: index,
                    offset: variant.offset,
                    angle,
                });
            }
            ensure!(
                !given.is_empty(),
                "no allowed orientation of piece {} fits the strip width",
                piece.id
            );
            areas.push(
                rotated_piece(piece, given[0].angle, 1.0)?
                    .polygon
                    .unsigned_area(),
            );
            choices.push(given);
        }
        Ok(Self {
            width: instance.width,
            shapes,
            choices,
            areas,
            cache: RefCell::new(HashMap::new()),
            self_reflections: RefCell::new(HashMap::new()),
            nfp_builds: Cell::new(0),
            nfp_hits: Cell::new(0),
            nfp_seconds: Cell::new(0.0),
            maximum_cover: Cell::new(0.0),
        })
    }

    fn n(&self) -> usize {
        self.choices.len()
    }
    fn size(&self, piece: usize, p: Position) -> [f64; 2] {
        self.shapes[self.choices[piece][p.orientation].shape].dimensions
    }

    fn nfp(&self, fixed: usize, moving: usize) -> Result<Rc<Nfp>> {
        if let Some(value) = self.cache.borrow().get(&(fixed, moving)) {
            bump(&self.nfp_hits, 1);
            return Ok(value.clone());
        }
        let started = Instant::now();
        let value = Rc::new(
            minkowski_nfp(&self.shapes[fixed].polygon, &self.shapes[moving].polygon).with_context(
                || format!("cannot construct NFP for shape variants {fixed}/{moving}"),
            )?,
        );
        self.nfp_seconds
            .set(self.nfp_seconds.get() + started.elapsed().as_secs_f64());
        self.maximum_cover
            .set(self.maximum_cover.get().max(value.cover_distance));
        bump(&self.nfp_builds, 1);
        let mut cache = self.cache.borrow_mut();
        cache.insert((fixed, moving), value.clone());
        if fixed != moving {
            cache.insert((moving, fixed), Rc::new(value.reflected()));
        } else {
            self.self_reflections
                .borrow_mut()
                .insert(fixed, Rc::new(value.reflected()));
        }
        Ok(value)
    }

    fn pair_nfp(&self, moving: usize, p: Position, fixed: usize, q: Position) -> Result<Rc<Nfp>> {
        let fixed_shape = self.choices[fixed][q.orientation].shape;
        let moving_shape = self.choices[moving][p.orientation].shape;
        let nfp = self.nfp(fixed_shape, moving_shape)?;
        // The exact self-NFP is centrally symmetric, but finite-precision
        // overlay need not preserve bitwise symmetry. Choose one representation
        // for each unordered physical pair and reflect it for reverse queries,
        // just as for distinct shapes. This makes construction and global
        // verification evaluate exactly the same numerical forbidden region.
        if fixed_shape == moving_shape && moving > fixed {
            Ok(self.self_reflections.borrow()[&fixed_shape].clone())
        } else {
            Ok(nfp)
        }
    }

    fn length(&self, positions: &[Position]) -> f64 {
        positions
            .iter()
            .enumerate()
            .map(|(i, p)| p.x + self.size(i, *p)[0])
            .fold(0.0, f64::max)
    }

    fn decode(&self, positions: &[Position]) -> Vec<Placement> {
        positions
            .iter()
            .enumerate()
            .map(|(i, p)| Placement {
                x: p.x,
                y: p.y,
                angle: self.choices[i][p.orientation].angle,
            })
            .collect()
    }
}

struct Solver<'a> {
    model: Prepared,
    config: &'a Config,
    cancel: &'a dyn Fn() -> bool,
    deadline: Option<Instant>,
    rng: Xoshiro256PlusPlus,
    statistics: Statistics,
}

impl<'a> Solver<'a> {
    fn stopped(&self) -> bool {
        (self.cancel)()
            || self
                .deadline
                .is_some_and(|deadline| Instant::now() >= deadline)
    }

    fn pair_penalty(&self, i: usize, p: Position, j: usize, q: Position) -> Result<f64> {
        bump(&self.statistics.penalty_evaluations, 1);
        // This exact positive-area broad-phase avoids building irrelevant NFPs.
        let a = self.model.size(i, p);
        let b = self.model.size(j, q);
        if p.x + a[0] <= q.x || q.x + b[0] <= p.x || p.y + a[1] <= q.y || q.y + b[1] <= p.y {
            return Ok(0.0);
        }
        Ok(self
            .model
            .pair_nfp(i, p, j, q)?
            .penalty(p.x - q.x, p.y - q.y))
    }

    fn total(&self, positions: &[Position], weights: Option<&[f64]>) -> Result<f64> {
        let mut sum = 0.0;
        for (i, p) in positions.iter().enumerate() {
            for (j, q) in positions.iter().enumerate().skip(i + 1) {
                sum += self.pair_penalty(i, *p, j, *q)?
                    * weights.map_or(1.0, |w| w[i * self.model.n() + j]);
            }
        }
        Ok(sum)
    }

    fn local_score(
        &self,
        k: usize,
        candidate: Position,
        positions: &[Position],
        weights: Option<&[f64]>,
    ) -> Result<f64> {
        positions
            .iter()
            .enumerate()
            .filter(|(i, _)| *i != k)
            .map(|(j, q)| {
                Ok(self.pair_penalty(k, candidate, j, *q)?
                    * weights.map_or(1.0, |w| w[k * self.model.n() + j]))
            })
            .sum()
    }

    #[allow(clippy::too_many_arguments)]
    fn line_search(
        &self,
        piece: usize,
        candidate: Position,
        positions: &[Position],
        weights: Option<&[f64]>,
        used: Option<&[bool]>,
        axis: usize,
        limit: f64,
        leftmost: bool,
    ) -> Result<super::nfp::LineResult> {
        let moving = self.model.size(piece, candidate);
        let mut values = Vec::new();
        for (other, &fixed) in positions.iter().enumerate() {
            if other == piece || used.is_some_and(|u| !u[other]) {
                continue;
            }
            let fixed_size = self.model.size(other, fixed);
            let separated = if axis == 0 {
                candidate.y + moving[1] <= fixed.y || fixed.y + fixed_size[1] <= candidate.y
            } else {
                candidate.x + moving[0] <= fixed.x || fixed.x + fixed_size[0] <= candidate.x
            };
            if separated {
                continue;
            }
            values.push((
                self.model.pair_nfp(piece, candidate, other, fixed)?,
                [fixed.x, fixed.y],
                weights.map_or(1.0, |w| w[piece * self.model.n() + other]),
            ));
        }
        let obstacles = values
            .iter()
            .map(|(nfp, offset, weight)| Obstacle {
                nfp,
                offset: *offset,
                weight: *weight,
            })
            .collect::<Vec<_>>();
        let (fixed, current) = if axis == 0 {
            (candidate.y, candidate.x)
        } else {
            (candidate.x, candidate.y)
        };
        let result = minimize_line(
            &obstacles,
            axis,
            fixed,
            0.0,
            limit.max(0.0),
            current,
            leftmost,
        )?;
        bump(&self.statistics.line_searches, 1);
        bump(&self.statistics.line_events, result.events);
        bump(
            &self.statistics.penalty_evaluations,
            result.penalty_evaluations,
        );
        Ok(result)
    }

    fn construct(&self) -> Result<Vec<Position>> {
        let n = self.model.n();
        let mut positions = vec![Position::default(); n];
        let mut length = 1.0;
        for (i, p) in positions.iter_mut().enumerate() {
            for orientation in 1..self.model.choices[i].len() {
                let candidate = Position { orientation, ..*p };
                if self.model.size(i, candidate)[0] < self.model.size(i, *p)[0] - EPS {
                    p.orientation = orientation;
                }
            }
            length += self.model.size(i, *p)[0];
        }
        ensure!(length.is_finite(), "initial strip length overflow");
        let mut order = (0..n).collect::<Vec<_>>();
        order.sort_by(|&i, &j| {
            self.model.size(j, positions[j])[0].total_cmp(&self.model.size(i, positions[i])[0])
        });
        let mut used = vec![false; n];
        for i in order {
            ensure!(
                !(self.cancel)(),
                "FITS cancelled before an initial feasible solution was available"
            );
            let size = self.model.size(i, positions[i]);
            positions[i].x = length - size[0];
            positions[i].y = (self.model.width - size[1]).max(0.0);
            for pass in 0..1000 {
                let old = positions[i];
                let x = self.line_search(
                    i,
                    positions[i],
                    &positions,
                    None,
                    Some(&used),
                    0,
                    positions[i].x,
                    true,
                )?;
                ensure!(
                    x.score <= IMPROVE_EPS,
                    "FITS construction lost a feasible horizontal position"
                );
                positions[i].x = x.position;
                let y = self.line_search(
                    i,
                    positions[i],
                    &positions,
                    None,
                    Some(&used),
                    1,
                    positions[i].y,
                    true,
                )?;
                ensure!(
                    y.score <= IMPROVE_EPS,
                    "FITS construction lost a feasible vertical position"
                );
                positions[i].y = y.position;
                if (old.x - positions[i].x).abs() + (old.y - positions[i].y).abs() <= EPS {
                    break;
                }
                ensure!(pass < 999, "FITS construction translation guard reached");
                ensure!(
                    !(self.cancel)(),
                    "FITS cancelled during initial construction"
                );
            }
            used[i] = true;
        }
        let residual = self.total(&positions, None)?;
        ensure!(
            residual <= IMPROVE_EPS,
            "FITS construction is not overlap-free (total directional depth={residual:.17e})"
        );
        shift_left(&mut positions);
        Ok(positions)
    }

    fn reorient(&self, piece: usize, old: Position, orientation: usize, length: f64) -> Position {
        let before = self.model.choices[piece][old.orientation];
        let after = self.model.choices[piece][orientation];
        let mut p = Position {
            x: old.x + after.offset[0] - before.offset[0],
            y: old.y + after.offset[1] - before.offset[1],
            orientation,
        };
        let size = self.model.size(piece, p);
        p.x = p.x.clamp(0.0, (length - size[0]).max(0.0));
        p.y = p.y.clamp(0.0, (self.model.width - size[1]).max(0.0));
        p
    }

    fn search_neighbor(
        &mut self,
        piece: usize,
        orientation: usize,
        positions: &[Position],
        weights: &[f64],
        length: f64,
    ) -> Result<Position> {
        let mut candidate = self.reorient(piece, positions[piece], orientation, length);
        let size = self.model.size(piece, candidate);
        let mut old = self.local_score(piece, candidate, positions, Some(weights))?;
        if old <= IMPROVE_EPS {
            return Ok(candidate);
        }
        for pass in 0..self.config.max_axis_passes {
            if self.stopped() {
                return Ok(candidate);
            }
            let axis = pass % 2;
            let limit = if axis == 0 {
                length - size[0]
            } else {
                self.model.width - size[1]
            };
            let step = self.line_search(
                piece,
                candidate,
                positions,
                Some(weights),
                None,
                axis,
                limit,
                false,
            )?;
            if step.score < old - IMPROVE_EPS {
                if axis == 0 {
                    candidate.x = step.position;
                } else {
                    candidate.y = step.position;
                }
                old = step.score;
                if old <= IMPROVE_EPS {
                    return Ok(candidate);
                }
            } else if pass > 0 {
                return Ok(candidate);
            }
        }
        self.statistics.axis_budget_hits += 1;
        Ok(candidate)
    }

    fn improve(
        &mut self,
        positions: &mut [Position],
        weights: &[f64],
        length: f64,
    ) -> Result<Vec<Position>> {
        self.statistics.local_searches += 1;
        let mut best = positions.to_vec();
        let mut raw = self.total(positions, None)?;
        let mut best_raw = raw;
        let n = self.model.n();
        let mut active = vec![true; n];
        let budget = self
            .config
            .max_sweeps
            .checked_mul(n)
            .context("FITS sweep budget overflow")?;
        for _ in 0..budget {
            let available = (0..n).filter(|&i| active[i]).collect::<Vec<_>>();
            if available.is_empty() || best_raw <= IMPROVE_EPS || self.stopped() {
                return Ok(best);
            }
            let k = available[self.rng.random_range(0..available.len())];
            self.statistics.neighbor_visits += 1;
            let mut orientations = (0..self.model.choices[k].len()).collect::<Vec<_>>();
            orientations.shuffle(&mut self.rng);
            let old_weighted = self.local_score(k, positions[k], positions, Some(weights))?;
            let old_raw = self.local_score(k, positions[k], positions, None)?;
            let mut accepted = false;
            for orientation in orientations {
                if self.model.size(
                    k,
                    Position {
                        orientation,
                        ..positions[k]
                    },
                )[0] > length + EPS
                {
                    continue;
                }
                let candidate = self.search_neighbor(k, orientation, positions, weights, length)?;
                let candidate_raw =
                    (raw - old_raw + self.local_score(k, candidate, positions, None)?).max(0.0);
                if candidate_raw < best_raw - IMPROVE_EPS {
                    best = positions.to_vec();
                    best[k] = candidate;
                    best_raw = candidate_raw;
                    if best_raw <= IMPROVE_EPS {
                        return Ok(best);
                    }
                }
                let weighted = self.local_score(k, candidate, positions, Some(weights))?;
                if weighted < old_weighted - IMPROVE_EPS {
                    for j in 0..n {
                        if j != k
                            && (self.pair_penalty(k, positions[k], j, positions[j])? > EPS
                                || self.pair_penalty(k, candidate, j, positions[j])? > EPS)
                        {
                            active[j] = true;
                        }
                    }
                    positions[k] = candidate;
                    raw = candidate_raw;
                    accepted = true;
                    self.statistics.accepted_moves += 1;
                    break;
                }
            }
            if !accepted {
                active[k] = false;
            }
        }
        self.statistics.sweep_budget_hits += 1;
        Ok(best)
    }

    fn minimize_overlap(
        &mut self,
        mut current: Vec<Position>,
        length: f64,
    ) -> Result<Vec<Position>> {
        let n = self.model.n();
        let entries = n
            .checked_mul(n)
            .context("FITS weight matrix size overflow")?;
        ensure!(
            entries <= 25_000_000,
            "FITS weight matrix exceeds 25 million entries"
        );
        let mut weights = vec![1.0; entries];
        let mut best = current.clone();
        let mut best_raw = self.total(&best, None)?;
        let mut stagnation = 0;
        for _ in 0..self.config.max_gls {
            if stagnation >= self.config.max_stagnation || self.stopped() {
                break;
            }
            self.statistics.gls_calls += 1;
            let candidate = self.improve(&mut current, &weights, length)?;
            let candidate_raw = self.total(&candidate, None)?;
            if candidate_raw < best_raw - IMPROVE_EPS {
                best = candidate;
                best_raw = candidate_raw;
                stagnation = 0;
            } else {
                stagnation += 1;
            }
            if best_raw <= IMPROVE_EPS {
                return Ok(best);
            }
            let mut overlaps = Vec::new();
            let mut maximum: f64 = 0.0;
            for i in 0..n {
                for j in i + 1..n {
                    let penalty = self.pair_penalty(i, current[i], j, current[j])?;
                    maximum = maximum.max(penalty);
                    if penalty > EPS {
                        overlaps.push((i, j, penalty));
                    }
                }
            }
            if maximum <= EPS {
                return Ok(current);
            }
            // Equation (29): update every overlapping pair, not only maxima.
            for (i, j, penalty) in overlaps {
                weights[i * n + j] += penalty / maximum;
                weights[j * n + i] = weights[i * n + j];
                self.statistics.max_weight = self.statistics.max_weight.max(weights[i * n + j]);
            }
            self.statistics.weight_updates += 1;
        }
        Ok(best)
    }

    fn relocate_protruding(&mut self, positions: &mut [Position], length: f64) -> Result<()> {
        for (i, p) in positions.iter_mut().enumerate() {
            let mut size = self.model.size(i, *p);
            if p.x + size[0] <= length + EPS {
                continue;
            }
            if size[0] > length + EPS {
                let choices = (0..self.model.choices[i].len())
                    .filter(|&orientation| {
                        self.model.size(i, Position { orientation, ..*p })[0] <= length + EPS
                    })
                    .collect::<Vec<_>>();
                ensure!(
                    !choices.is_empty(),
                    "no orientation fits the FITS lower-bound length"
                );
                p.orientation = choices[self.rng.random_range(0..choices.len())];
                size = self.model.size(i, *p);
            }
            let x_max = (length - size[0]).max(0.0);
            let y_max = (self.model.width - size[1]).max(0.0);
            p.x = if x_max == 0.0 {
                0.0
            } else {
                self.rng.random_range(0.0..x_max)
            };
            p.y = if y_max == 0.0 {
                0.0
            } else {
                self.rng.random_range(0.0..y_max)
            };
        }
        Ok(())
    }

    fn lower_bound(&self) -> f64 {
        let area = self.model.areas.iter().sum::<f64>() / self.model.width;
        self.model
            .choices
            .iter()
            .map(|choices| {
                choices
                    .iter()
                    .map(|c| self.model.shapes[c.shape].dimensions[0])
                    .fold(f64::INFINITY, f64::min)
            })
            .fold(area, f64::max)
    }
}

fn shift_left(positions: &mut [Position]) {
    let x = positions.iter().map(|p| p.x).fold(f64::INFINITY, f64::min);
    if x > EPS {
        for p in positions {
            p.x -= x;
        }
    }
}

/// Solve using continuous FITS. Time budget begins after a feasible initial
/// layout exists. Cancellation before that point is an explicit error; later
/// cancellation returns the last feasible incumbent.
pub fn solve(
    instance: &Instance,
    config: &Config,
    progress: &mut dyn FnMut(&Progress),
    cancel: &dyn Fn() -> bool,
) -> Result<Solution> {
    let started = Instant::now();
    instance.validate()?;
    config.validate()?;
    let model = Prepared::new(instance, cancel)?;
    let preparation_seconds = started.elapsed().as_secs_f64();
    let construction_started = Instant::now();
    let mut solver = Solver {
        model,
        config,
        cancel,
        deadline: None,
        rng: Xoshiro256PlusPlus::seed_from_u64(config.seed),
        statistics: Statistics {
            max_weight: 1.0,
            ..Statistics::default()
        },
    };
    let mut current = solver.construct()?;
    let initial = current.clone();
    let initial_length = solver.model.length(&current);
    let construction_seconds = construction_started.elapsed().as_secs_f64();
    let optimization_started = Instant::now();
    solver.deadline = config
        .time_limit
        .map(|d| {
            optimization_started
                .checked_add(d)
                .context("FITS time limit overflow")
        })
        .transpose()?;
    let lower_bound = solver.lower_bound();
    let area: f64 = solver.model.areas.iter().sum();
    let mut best = current.clone();
    let mut best_length = initial_length;
    let mut trial = initial_length;
    let mut overlap = 0.0;
    let mut trace = vec![TraceEntry {
        iteration: 0,
        trial_length: trial,
        best_length,
        overlap,
        elapsed_seconds: started.elapsed().as_secs_f64(),
        feasible: true,
    }];
    progress(&Progress {
        method: Method::Fits,
        iteration: 0,
        length: best_length,
        density: area / (instance.width * best_length),
        elapsed_seconds: started.elapsed().as_secs_f64(),
    });
    for iteration in 1..=config.max_outer {
        if solver.stopped() || best_length <= lower_bound + IMPROVE_EPS {
            break;
        }
        if overlap <= IMPROVE_EPS {
            shift_left(&mut current);
            trial = solver.model.length(&current);
        } else {
            trial *= 1.0 + config.r_inc;
        }
        if trial >= best_length - EPS {
            trial = ((1.0 - config.r_dec) * best_length).max(lower_bound);
            current = best.clone();
            solver.relocate_protruding(&mut current, trial)?;
        }
        overlap = solver.total(&current, None)?;
        if overlap > IMPROVE_EPS {
            current = solver.minimize_overlap(current, trial)?;
        }
        overlap = solver.total(&current, None)?;
        let feasible = overlap <= IMPROVE_EPS;
        if feasible {
            shift_left(&mut current);
            let candidate_length = solver.model.length(&current);
            if candidate_length < best_length - EPS {
                best_length = candidate_length;
                best = current.clone();
            }
        }
        let elapsed_seconds = started.elapsed().as_secs_f64();
        trace.push(TraceEntry {
            iteration,
            trial_length: trial,
            best_length,
            overlap,
            elapsed_seconds,
            feasible,
        });
        progress(&Progress {
            method: Method::Fits,
            iteration,
            length: best_length,
            density: area / (instance.width * best_length),
            elapsed_seconds,
        });
    }
    let optimization_seconds = optimization_started.elapsed().as_secs_f64();
    let positions = solver.model.decode(&best);
    let validation_started = Instant::now();
    let validation = validate_layout(instance, &positions, best_length, 1e-8)?;
    ensure!(
        validation.valid,
        "FITS final layout failed independent polygon-area validation: {validation:?}"
    );
    let validation_seconds = validation_started.elapsed().as_secs_f64();
    let stop_reason = if cancel() {
        "cancelled"
    } else if config
        .time_limit
        .is_some_and(|d| optimization_started.elapsed() >= d)
    {
        "time_budget"
    } else if best_length <= lower_bound + IMPROVE_EPS {
        "lower_bound"
    } else {
        "iteration_budget"
    };
    let stats = &solver.statistics;
    let diagnostics = serde_json::json!({
        "backend": "Rust", "rng": "Xoshiro256PlusPlus", "construction_seconds": construction_seconds,
        "optimization_seconds": optimization_seconds, "validation_seconds": validation_seconds,
        "stop_reason": stop_reason, "shape_variants": solver.model.shapes.len(),
        "nfp_builds": solver.model.nfp_builds.get(), "nfp_cache_hits": solver.model.nfp_hits.get(),
        "nfp_build_seconds": solver.model.nfp_seconds.get(), "nfp_maximum_cover_distance": solver.model.maximum_cover.get(),
        "nfp_precision": "geo/i_overlay adaptive integer overlay; whole-cell coverage checked; explicit outward cover if needed",
        "line_searches": stats.line_searches.get(), "line_events": stats.line_events.get(),
        "penalty_evaluations": stats.penalty_evaluations.get(), "local_searches": stats.local_searches,
        "neighbor_visits": stats.neighbor_visits, "accepted_moves": stats.accepted_moves, "gls_calls": stats.gls_calls,
        "weight_updates": stats.weight_updates, "max_weight": stats.max_weight,
        "sweep_budget_hits": stats.sweep_budget_hits, "axis_budget_hits": stats.axis_budget_hits,
        "validation": validation,
    });
    Ok(Solution {
        method: Method::Fits,
        positions,
        initial_positions: solver.model.decode(&initial),
        length: best_length,
        initial_length,
        lower_bound,
        density: area / (instance.width * best_length),
        elapsed_seconds: started.elapsed().as_secs_f64(),
        preparation_seconds,
        search_seconds: construction_seconds + optimization_seconds,
        trace,
        diagnostics,
    })
}
