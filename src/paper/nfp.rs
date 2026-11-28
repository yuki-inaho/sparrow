//! Continuous no-fit polygons and the FITS coordinate-line minimum.
//!
//! The directional-depth and boundary-event sweep are a Rust translation of
//! the supplied MIT-licensed `cpp/polygon.cpp` (Copyright (c) 2026).
//! A boundary contact has zero penalty. All rings, including holes, participate
//! in the even/odd predicate; a nonzero edge is never removed by a tolerance.

use anyhow::{Context, Result, ensure};
use geo::algorithm::buffer::{BufferStyle, LineJoin};
use geo::algorithm::unary_union;
use geo::{
    Area, BooleanOps, BoundingRect, Buffer, ConvexHull, Coord, IsConvex, MapCoords, MultiPoint,
    MultiPolygon, Polygon, Relate, TriangulateEarcut, Validation,
};

pub(crate) const EPS: f64 = 1e-9;
pub(crate) const IMPROVE_EPS: f64 = 1e-8;
type Point = [f64; 2];

#[derive(Clone, Copy, Debug)]
struct Edge {
    a: Point,
    b: Point,
}
#[derive(Clone, Copy)]
struct Affine {
    slope: f64,
    intercept: f64,
}
impl Affine {
    fn at(self, x: f64) -> f64 {
        self.slope * x + self.intercept
    }
}
#[derive(Clone, Copy)]
struct Segment {
    lo: f64,
    hi: f64,
    line: Affine,
}
#[derive(Clone, Copy)]
struct Event {
    x: f64,
    slope_delta: f64,
    intercept_delta: f64,
    point_adjustment: f64,
}

fn sort_unique(values: &mut Vec<f64>) {
    values.sort_by(f64::total_cmp);
    values.dedup_by(|a, b| (*a - *b).abs() <= EPS);
}

/// Boundary of the forbidden translations of a moving polygon relative to a
/// fixed polygon. Its rings may include disconnected components and holes.
#[derive(Clone, Debug)]
pub struct Nfp {
    edges: Vec<Edge>,
    bounds: [f64; 4],
    /// Numerical outward cover applied during boolean union, in input units.
    pub cover_distance: f64,
}

impl Nfp {
    pub fn new(rings: &[Vec<Point>]) -> Result<Self> {
        let mut edges = Vec::new();
        let mut bounds = [
            f64::INFINITY,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NEG_INFINITY,
        ];
        for ring in rings {
            ensure!(ring.len() >= 3, "NFP rings require at least three vertices");
            for (index, &a) in ring.iter().enumerate() {
                ensure!(
                    a.into_iter().all(f64::is_finite),
                    "NFP coordinates must be finite"
                );
                let b = ring[(index + 1) % ring.len()];
                bounds[0] = bounds[0].min(a[0]);
                bounds[1] = bounds[1].min(a[1]);
                bounds[2] = bounds[2].max(a[0]);
                bounds[3] = bounds[3].max(a[1]);
                if a != b {
                    edges.push(Edge { a, b });
                }
            }
        }
        ensure!(!edges.is_empty(), "an NFP cannot be empty");
        Ok(Self {
            edges,
            bounds,
            cover_distance: 0.0,
        })
    }

    pub fn edge_count(&self) -> usize {
        self.edges.len()
    }

    /// Reversing fixed and moving shapes centrally reflects the NFP.
    pub fn reflected(&self) -> Self {
        Self {
            edges: self
                .edges
                .iter()
                .map(|e| Edge {
                    a: [-e.a[0], -e.a[1]],
                    b: [-e.b[0], -e.b[1]],
                })
                .collect(),
            bounds: [
                -self.bounds[2],
                -self.bounds[3],
                -self.bounds[0],
                -self.bounds[1],
            ],
            cover_distance: self.cover_distance,
        }
    }

    /// Interior membership, explicitly excluding every boundary segment.
    pub fn contains(&self, x: f64, y: f64) -> bool {
        if !x.is_finite()
            || !y.is_finite()
            || x < self.bounds[0] - EPS
            || x > self.bounds[2] + EPS
            || y < self.bounds[1] - EPS
            || y > self.bounds[3] + EPS
        {
            return false;
        }
        let mut inside = false;
        for edge in &self.edges {
            let dx = edge.b[0] - edge.a[0];
            let dy = edge.b[1] - edge.a[1];
            let cross = dx * (y - edge.a[1]) - dy * (x - edge.a[0]);
            if cross.abs() <= EPS * dx.hypot(dy).max(1.0)
                && x >= edge.a[0].min(edge.b[0]) - EPS
                && x <= edge.a[0].max(edge.b[0]) + EPS
                && y >= edge.a[1].min(edge.b[1]) - EPS
                && y <= edge.a[1].max(edge.b[1]) + EPS
            {
                return false;
            }
            if (edge.a[1] > y) != (edge.b[1] > y) {
                let crossing = edge.a[0] + (y - edge.a[1]) * dx / dy;
                if crossing > x {
                    inside = !inside;
                }
            }
        }
        inside
    }

    fn crossings(&self, axis: usize, fixed: f64) -> Vec<f64> {
        let other = 1 - axis;
        let mut hits = Vec::with_capacity(self.edges.len());
        for edge in &self.edges {
            let den = edge.b[other] - edge.a[other];
            if den.abs() <= EPS {
                if (edge.a[other] - fixed).abs() <= EPS {
                    hits.extend([edge.a[axis], edge.b[axis]]);
                }
                continue;
            }
            let t = (fixed - edge.a[other]) / den;
            if (-EPS..=1.0 + EPS).contains(&t) {
                hits.push(edge.a[axis] + t.clamp(0.0, 1.0) * (edge.b[axis] - edge.a[axis]));
            }
        }
        sort_unique(&mut hits);
        hits
    }

    pub fn depths(&self, x: f64, y: f64) -> Point {
        if !self.contains(x, y) {
            return [0.0, 0.0];
        }
        let position = [x, y];
        let mut out = [f64::INFINITY; 2];
        for axis in 0..2 {
            for hit in self.crossings(axis, position[1 - axis]) {
                out[axis] = out[axis].min((hit - position[axis]).abs());
            }
        }
        out
    }

    pub fn penalty(&self, x: f64, y: f64) -> f64 {
        if x <= self.bounds[0] + EPS
            || x >= self.bounds[2] - EPS
            || y <= self.bounds[1] + EPS
            || y >= self.bounds[3] - EPS
        {
            return 0.0;
        }
        let d = self.depths(x, y);
        d[0].min(d[1])
    }

    /// Exact affine lower envelope between topology-changing coordinates.
    /// At projections of concave vertices the value itself may be discontinuous;
    /// `minimize_line` therefore evaluates every event separately as well.
    fn segments(&self, axis: usize, fixed: f64, lo: f64, hi: f64) -> Result<Vec<Segment>> {
        let mut result = Vec::new();
        let other = 1 - axis;
        if hi - lo <= EPS
            || fixed <= self.bounds[other] + EPS
            || fixed >= self.bounds[other + 2] - EPS
        {
            return Ok(result);
        }
        let hits = self.crossings(axis, fixed);
        let mut cuts = vec![lo, hi];
        for x in self
            .edges
            .iter()
            .flat_map(|e| [e.a[axis], e.b[axis]])
            .chain(hits.iter().copied())
        {
            if x > lo + EPS && x < hi - EPS {
                cuts.push(x);
            }
        }
        sort_unique(&mut cuts);
        for bounds in cuts.windows(2) {
            let (a, b) = (bounds[0], bounds[1]);
            let mid = (a + b) * 0.5;
            let point = if axis == 0 {
                [mid, fixed]
            } else {
                [fixed, mid]
            };
            if b - a <= EPS || !self.contains(point[0], point[1]) {
                continue;
            }
            let left = hits
                .iter()
                .copied()
                .filter(|x| *x < mid)
                .fold(f64::NEG_INFINITY, f64::max);
            let right = hits
                .iter()
                .copied()
                .filter(|x| *x > mid)
                .fold(f64::INFINITY, f64::min);
            let (up, down) = self.perpendicular_exit_lines(axis, fixed, mid);
            ensure!(
                left.is_finite()
                    && right.is_finite()
                    && up.at(mid).is_finite()
                    && down.at(mid).is_finite(),
                "cannot identify NFP exit edges (axis={axis}, fixed={fixed}, interval=[{a},{b}])"
            );
            let lines = [
                Affine {
                    slope: 1.0,
                    intercept: -left,
                },
                Affine {
                    slope: -1.0,
                    intercept: right,
                },
                up,
                down,
            ];
            let mut subcuts = vec![a, b];
            for (i, first) in lines.iter().enumerate() {
                for second in &lines[i + 1..] {
                    let den = first.slope - second.slope;
                    if den.abs() <= EPS {
                        continue;
                    }
                    let x = (second.intercept - first.intercept) / den;
                    if x > a + EPS && x < b - EPS {
                        subcuts.push(x);
                    }
                }
            }
            sort_unique(&mut subcuts);
            for bounds in subcuts.windows(2) {
                let middle = (bounds[0] + bounds[1]) * 0.5;
                let line = *lines
                    .iter()
                    .min_by(|a, b| a.at(middle).total_cmp(&b.at(middle)))
                    .unwrap();
                result.push(Segment {
                    lo: bounds[0],
                    hi: bounds[1],
                    line,
                });
            }
        }
        Ok(result)
    }

    fn perpendicular_exit_lines(&self, axis: usize, fixed: f64, mid: f64) -> (Affine, Affine) {
        let other = 1 - axis;
        let mut up = Affine {
            slope: 0.0,
            intercept: f64::INFINITY,
        };
        let mut down = up;
        let mut best_up = f64::INFINITY;
        let mut best_down = f64::INFINITY;
        for edge in &self.edges {
            let den = edge.b[axis] - edge.a[axis];
            if den.abs() <= EPS
                || mid < edge.a[axis].min(edge.b[axis]) - EPS
                || mid > edge.a[axis].max(edge.b[axis]) + EPS
            {
                continue;
            }
            let slope = (edge.b[other] - edge.a[other]) / den;
            let intercept = edge.a[other] - slope * edge.a[axis];
            let delta = slope * mid + intercept - fixed;
            if delta > EPS && delta < best_up {
                best_up = delta;
                up = Affine {
                    slope,
                    intercept: intercept - fixed,
                };
            }
            if delta < -EPS && -delta < best_down {
                best_down = -delta;
                down = Affine {
                    slope: -slope,
                    intercept: fixed - intercept,
                };
            }
        }
        (up, down)
    }
}

/// A translated, non-negatively weighted pair penalty along a coordinate line.
pub struct Obstacle<'a> {
    pub nfp: &'a Nfp,
    pub offset: Point,
    pub weight: f64,
}

#[derive(Clone, Copy, Debug)]
pub struct LineResult {
    pub position: f64,
    pub score: f64,
    pub events: usize,
    pub penalty_evaluations: usize,
}

fn line_score(obstacles: &[Obstacle<'_>], axis: usize, fixed: f64, position: f64) -> f64 {
    obstacles
        .iter()
        .map(|ob| {
            let p = if axis == 0 {
                [position, fixed]
            } else {
                [fixed, position]
            };
            ob.weight * ob.nfp.penalty(p[0] - ob.offset[0], p[1] - ob.offset[1])
        })
        .sum()
}

fn pair_events(ob: &Obstacle<'_>, axis: usize, fixed: f64, lo: f64, hi: f64) -> Result<Vec<Event>> {
    let shift = ob.offset[axis];
    let relative_fixed = fixed - ob.offset[1 - axis];
    let mut events = Vec::new();
    for segment in ob
        .nfp
        .segments(axis, relative_fixed, lo - shift, hi - shift)?
    {
        let intercept = segment.line.intercept - segment.line.slope * shift;
        events.push(Event {
            x: segment.lo + shift,
            slope_delta: segment.line.slope,
            intercept_delta: intercept,
            point_adjustment: 0.0,
        });
        events.push(Event {
            x: segment.hi + shift,
            slope_delta: -segment.line.slope,
            intercept_delta: -intercept,
            point_adjustment: 0.0,
        });
    }
    events.sort_by(|a, b| a.x.total_cmp(&b.x));
    let mut result = Vec::new();
    let (mut slope, mut intercept) = (0.0, 0.0);
    let mut k = 0;
    while k < events.len() {
        let x = events[k].x;
        let (mut ds, mut dc) = (0.0, 0.0);
        let mut end = k;
        while end < events.len() && (events[end].x - x).abs() <= EPS {
            ds += events[end].slope_delta;
            dc += events[end].intercept_delta;
            end += 1;
        }
        slope += ds;
        intercept += dc;
        let p = if axis == 0 {
            [x - shift, relative_fixed]
        } else {
            [relative_fixed, x - shift]
        };
        let actual = ob.nfp.penalty(p[0], p[1]);
        result.push(Event {
            x,
            slope_delta: ob.weight * ds,
            intercept_delta: ob.weight * dc,
            point_adjustment: ob.weight * (actual - slope * x - intercept),
        });
        k = end;
    }
    Ok(result)
}

/// Minimize a weighted sum of directional depths over one continuous axis.
/// `leftmost` is used by construction; local search prefers the nearest current
/// position when multiple candidates have the same score.
#[allow(clippy::too_many_arguments)]
pub fn minimize_line(
    obstacles: &[Obstacle<'_>],
    axis: usize,
    fixed: f64,
    lo: f64,
    hi: f64,
    current: f64,
    leftmost: bool,
) -> Result<LineResult> {
    ensure!(axis <= 1, "line-search axis must be 0 or 1");
    ensure!(
        [fixed, lo, hi, current].into_iter().all(f64::is_finite),
        "line-search coordinates must be finite"
    );
    ensure!(lo <= hi, "empty feasible line-search interval");
    ensure!(
        obstacles.iter().all(|o| o.weight.is_finite()
            && o.weight >= 0.0
            && o.offset.into_iter().all(f64::is_finite)),
        "line-search weights must be finite and nonnegative, and offsets finite"
    );
    let current = current.clamp(lo, hi);
    if hi - lo <= EPS {
        return Ok(LineResult {
            position: lo,
            score: line_score(obstacles, axis, fixed, lo),
            events: 0,
            penalty_evaluations: obstacles.len(),
        });
    }
    let empty = |x| Event {
        x,
        slope_delta: 0.0,
        intercept_delta: 0.0,
        point_adjustment: 0.0,
    };
    let mut events = vec![empty(lo), empty(hi), empty(current)];
    let mut evaluations = 0;
    for ob in obstacles.iter().filter(|o| o.weight > 0.0) {
        let pair = pair_events(ob, axis, fixed, lo, hi)?;
        evaluations += pair.len();
        events.extend(pair);
    }
    events.sort_by(|a, b| a.x.total_cmp(&b.x));
    let old_score = line_score(obstacles, axis, fixed, current);
    let mut best = LineResult {
        position: current,
        score: old_score,
        events: events.len(),
        penalty_evaluations: evaluations,
    };
    let (mut slope, mut intercept) = (0.0, 0.0);
    let mut k = 0;
    while k < events.len() {
        let x = events[k].x.clamp(lo, hi);
        let (mut ds, mut dc, mut correction) = (0.0, 0.0, 0.0);
        let mut end = k;
        while end < events.len() && (events[end].x - events[k].x).abs() <= EPS {
            ds += events[end].slope_delta;
            dc += events[end].intercept_delta;
            correction += events[end].point_adjustment;
            end += 1;
        }
        slope += ds;
        intercept += dc;
        let score = (slope * x + intercept + correction).max(0.0);
        let tie = if leftmost { x } else { (x - current).abs() };
        let best_tie = if leftmost {
            best.position
        } else {
            (best.position - current).abs()
        };
        if score < best.score - IMPROVE_EPS
            || ((score - best.score).abs() <= IMPROVE_EPS && tie < best_tie - EPS)
        {
            best.position = x;
            best.score = score;
        }
        k = end;
    }
    best.score = line_score(obstacles, axis, fixed, best.position);
    best.penalty_evaluations += 2 * obstacles.len();
    if best.score > old_score + IMPROVE_EPS {
        best.position = current;
        best.score = old_score;
    }
    Ok(best)
}

fn convex_parts(polygon: &Polygon<f64>) -> Result<Vec<Polygon<f64>>> {
    if polygon.interiors().is_empty() && polygon.exterior().is_convex() {
        return Ok(vec![polygon.convex_hull()]);
    }
    let triangles = polygon
        .earcut_triangles()
        .into_iter()
        .map(|t| t.to_polygon())
        .collect::<Vec<_>>();
    ensure!(
        !triangles.is_empty(),
        "polygon triangulation produced no cells"
    );
    let tolerance = polygon.unsigned_area().max(1.0) * 1e-8;
    let area: f64 = triangles.iter().map(Area::unsigned_area).sum();
    let reconstruction = unary_union(&triangles);
    ensure!(
        (area - polygon.unsigned_area()).abs() <= tolerance
            && reconstruction.xor(polygon).unsigned_area() <= tolerance,
        "convex decomposition does not preserve polygon area and holes"
    );
    Ok(triangles)
}

fn cover_cells(cells: &[Polygon<f64>]) -> Result<(MultiPolygon<f64>, f64)> {
    let raw = unary_union(cells);
    raw.check_validation().context("invalid Minkowski union")?;
    ensure!(
        !raw.0.is_empty() && raw.unsigned_area() > 0.0,
        "empty Minkowski union"
    );
    // Integer/rational geometry often unions exactly: preserve exact contact
    // wherever every entire convex cell is already covered. Otherwise enclose
    // the explicitly quantified overlay-grid roundoff; never accept a lost cell.
    if cells.iter().all(|cell| raw.relate(cell).is_covers()) {
        return Ok((raw, 0.0));
    }
    let bounds = raw.bounding_rect().context("empty Minkowski bounds")?;
    let extent = bounds.width().max(bounds.height()).max(1.0);
    let cover = extent * 2.0_f64.powi(-27);
    let covered = raw.buffer_with_style(BufferStyle::new(cover).line_join(LineJoin::Miter(0.01)));
    covered
        .check_validation()
        .context("invalid numerical Minkowski enclosure")?;
    ensure!(
        cells.iter().all(|cell| covered.relate(cell).is_covers()),
        "Minkowski union does not contain every convex cell after numerical enclosure"
    );
    Ok((covered, cover))
}

/// Build P_fixed + (-P_moving) without replacing concave pieces by their hull.
/// Hole-preserving triangulation precedes convex Minkowski sums and union.
/// The union is independently checked to contain every constituent cell.
pub fn minkowski_nfp(fixed: &Polygon<f64>, moving: &Polygon<f64>) -> Result<Nfp> {
    fixed.check_validation().context("invalid fixed polygon")?;
    moving
        .check_validation()
        .context("invalid moving polygon")?;
    let a = convex_parts(fixed)?;
    let b = convex_parts(moving)?;
    let cell_count = a
        .len()
        .checked_mul(b.len())
        .context("Minkowski cell count overflow")?;
    ensure!(
        cell_count <= 1_000_000,
        "Minkowski sum exceeds one million convex cells"
    );
    let mut cells = Vec::with_capacity(cell_count);
    for first in &a {
        for second in &b {
            let points = first
                .exterior()
                .0
                .iter()
                .flat_map(|u| {
                    second
                        .exterior()
                        .0
                        .iter()
                        .map(move |v| geo::Point::new(u.x - v.x, u.y - v.y))
                })
                .collect::<Vec<_>>();
            let cell = MultiPoint(points).convex_hull();
            ensure!(cell.unsigned_area() > 0.0, "degenerate Minkowski cell");
            cells.push(cell);
        }
    }
    let (merged, cover) = cover_cells(&cells)?;
    // A separate union of reflected cells catches order/direction-sensitive
    // topology errors before caching an NFP for both ordered pairs.
    let reversed_cells = cells
        .iter()
        .map(|p| p.map_coords(|c| Coord { x: -c.x, y: -c.y }))
        .collect::<Vec<_>>();
    let (reversed, reverse_cover) = cover_cells(&reversed_cells)?;
    let reflected = reversed.map_coords(|c| Coord { x: -c.x, y: -c.y });
    let bounds = merged.bounding_rect().context("empty merged NFP")?;
    let extent = bounds.width().max(bounds.height()).max(1.0);
    let tolerance = extent * extent * 2.0_f64.powi(-23);
    ensure!(
        merged.xor(&reflected).unsigned_area() <= tolerance,
        "Minkowski union fails reverse-direction consistency"
    );
    let mut rings = Vec::new();
    for polygon in &merged.0 {
        for ring in std::iter::once(polygon.exterior()).chain(polygon.interiors()) {
            rings.push(ring.0.iter().map(|p| [p.x, p.y]).collect());
        }
    }
    let mut nfp = Nfp::new(&rings)?;
    nfp.cover_distance = cover.max(reverse_cover);
    Ok(nfp)
}
