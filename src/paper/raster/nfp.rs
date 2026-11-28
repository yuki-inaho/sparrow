//! Exact integer Minkowski differences and the reference FAST-9 candidates.
//!
//! Adapted from the supplied MIT-licensed C++ implementation (2026).

use std::cell::RefCell;
use std::collections::HashMap;

use anyhow::{Result, ensure};

use super::shape::{
    Interval, Line, RasterShape, check_dimensions, interval_depth, merge_intervals,
};

/// Every displacement of the moving shape that shares an occupied cell.
///
/// A no-fit raster retains disconnected rows and holes. It does not replace
/// either the shape or its forbidden displacement set by a convex hull.
#[derive(Debug)]
pub struct NoFitRaster {
    min_x: i32,
    min_y: i32,
    rows: Vec<Line>,
    columns: Vec<Line>,
    corners: Vec<[i32; 2]>,
    projections: [Vec<i32>; 2],
    breakpoints: RefCell<HashMap<(usize, i32), Vec<i32>>>,
}

impl NoFitRaster {
    pub fn new(first: &RasterShape, second: &RasterShape) -> Result<Self> {
        Self::with_control(first, second, &|| Ok(()))
    }

    pub(super) fn with_control(
        first: &RasterShape,
        second: &RasterShape,
        check: &dyn Fn() -> Result<()>,
    ) -> Result<Self> {
        let width = (first.width + second.width - 1) as usize;
        let height = (first.height + second.height - 1) as usize;
        // FAST uses a dense contour. Enforce its actual allocation bound too.
        check_dimensions(width + 6, height + 6)?;
        let mut result = Self {
            min_x: 1 - second.width,
            min_y: 1 - second.height,
            rows: minkowski_lines(&first.rows, &second.rows, check)?,
            columns: minkowski_lines(&first.columns, &second.columns, check)?,
            corners: Vec::new(),
            projections: [Vec::new(), Vec::new()],
            breakpoints: RefCell::new(HashMap::new()),
        };
        result.detect_fast_corners(check)?;
        Ok(result)
    }

    pub(super) fn line(&self, axis: usize, perpendicular: i32) -> &[Interval] {
        let (lines, origin) = if axis == 0 {
            (&self.rows, self.min_y)
        } else {
            (&self.columns, self.min_x)
        };
        let index = i64::from(perpendicular) - i64::from(origin);
        if index < 0 {
            return &[];
        }
        lines.get(index as usize).map_or(&[], Vec::as_slice)
    }

    pub fn contains(&self, x: i32, y: i32) -> bool {
        interval_depth(self.line(0, y), x) > 0
    }

    pub fn depths(&self, x: i32, y: i32) -> [i32; 2] {
        let horizontal = interval_depth(self.line(0, y), x);
        if horizontal == 0 {
            [0, 0]
        } else {
            [horizontal, interval_depth(self.line(1, x), y)]
        }
    }

    pub fn penetration(&self, x: i32, y: i32) -> i32 {
        let [horizontal, vertical] = self.depths(x, y);
        horizontal.min(vertical)
    }

    pub fn scanlines(&self, axis: usize) -> Result<Vec<[i32; 3]>> {
        ensure!(axis < 2, "axis must be 0 or 1");
        let (lines, origin) = if axis == 0 {
            (&self.rows, self.min_y)
        } else {
            (&self.columns, self.min_x)
        };
        Ok(lines
            .iter()
            .enumerate()
            .flat_map(|(index, line)| {
                line.iter()
                    .map(move |r| [index as i32 + origin, r.lo, r.hi])
            })
            .collect())
    }

    pub fn corners(&self) -> &[[i32; 2]] {
        &self.corners
    }

    pub(super) fn corner_projections(&self, axis: usize) -> &[i32] {
        &self.projections[axis]
    }

    /// Slope changes of the linearly interpolated integer penalty.
    /// Their union contains a minimum of any positive weighted sum.
    pub fn line_breakpoints(&self, axis: usize, perpendicular: i32) -> Result<Vec<i32>> {
        ensure!(axis < 2, "axis must be 0 or 1");
        if let Some(points) = self.breakpoints.borrow().get(&(axis, perpendicular)) {
            return Ok(points.clone());
        }
        let mut result = Vec::new();
        let line = self.line(axis, perpendicular);
        if let (Some(first), Some(last)) = (line.first(), line.last()) {
            let lower = first.lo - 1;
            let upper = last.hi + 1;
            let value = |coordinate| {
                if axis == 0 {
                    self.penetration(coordinate, perpendicular)
                } else {
                    self.penetration(perpendicular, coordinate)
                }
            };
            let mut previous = 0;
            let mut current = value(lower);
            for coordinate in lower..=upper {
                let next = value(coordinate + 1);
                if current - previous != next - current {
                    result.push(coordinate);
                }
                previous = current;
                current = next;
            }
        }
        self.breakpoints
            .borrow_mut()
            .insert((axis, perpendicular), result.clone());
        Ok(result)
    }

    pub(super) fn interval_count(&self) -> usize {
        self.rows.iter().chain(&self.columns).map(Vec::len).sum()
    }

    fn detect_fast_corners(&mut self, check: &dyn Fn() -> Result<()>) -> Result<()> {
        let width = self.columns.len();
        let height = self.rows.len();
        let stride = width + 6;
        let cells = stride * (height + 6);
        let mut filled = vec![0_u8; cells];
        let mut contour = vec![0_u8; cells];
        for (y, row) in self.rows.iter().enumerate() {
            check()?;
            for interval in row {
                let lo = (y + 3) * stride + (interval.lo - self.min_x + 3) as usize;
                let hi = (y + 3) * stride + (interval.hi - self.min_x + 4) as usize;
                filled[lo..hi].fill(1);
            }
        }
        for y in 3..height + 3 {
            check()?;
            for x in 3..width + 3 {
                let index = y * stride + x;
                if filled[index] != 0
                    && [index - 1, index + 1, index - stride, index + stride]
                        .iter()
                        .any(|&i| filled[i] == 0)
                {
                    contour[index] = 1;
                }
            }
        }
        const RING: [[i32; 2]; 16] = [
            [0, -3],
            [1, -3],
            [2, -2],
            [3, -1],
            [3, 0],
            [3, 1],
            [2, 2],
            [1, 3],
            [0, 3],
            [-1, 3],
            [-2, 2],
            [-3, 1],
            [-3, 0],
            [-3, -1],
            [-2, -2],
            [-1, -3],
        ];
        for y in 3..height + 3 {
            check()?;
            for x in 3..width + 3 {
                if contour[y * stride + x] == 0 {
                    continue;
                }
                let mut run = 0;
                for k in 0..24 {
                    let [dx, dy] = RING[k % 16];
                    let index = (y as i32 + dy) as usize * stride + (x as i32 + dx) as usize;
                    run = if contour[index] == 0 { run + 1 } else { 0 };
                    if run >= 9 {
                        self.corners
                            .push([x as i32 - 3 + self.min_x, y as i32 - 3 + self.min_y]);
                        break;
                    }
                }
            }
        }
        for axis in 0..2 {
            self.projections[axis] = self.corners.iter().map(|point| point[axis]).collect();
            self.projections[axis].sort_unstable();
            self.projections[axis].dedup();
        }
        Ok(())
    }
}

fn minkowski_lines(
    first: &[Line],
    second: &[Line],
    check: &dyn Fn() -> Result<()>,
) -> Result<Vec<Line>> {
    let mut output = vec![Vec::new(); first.len() + second.len() - 1];
    let offset = second.len() - 1;
    let mut contributions = 0_usize;
    for (a, first_line) in first.iter().enumerate() {
        check()?;
        if first_line.is_empty() {
            continue;
        }
        for (b, second_line) in second.iter().enumerate() {
            if b % 128 == 0 {
                check()?;
            }
            if second_line.is_empty() {
                continue;
            }
            let count = first_line.len().checked_mul(second_line.len());
            contributions = count
                .and_then(|n| contributions.checked_add(n))
                .ok_or_else(|| anyhow::anyhow!("NFP interval count overflow"))?;
            ensure!(
                contributions <= 25_000_000,
                "NFP construction exceeds 25 million interval contributions; reduce resolution or shape complexity"
            );
            let line = &mut output[a + offset - b];
            for ai in first_line {
                for bi in second_line {
                    line.push(Interval {
                        lo: ai.lo - bi.hi,
                        hi: ai.hi - bi.lo,
                    });
                }
            }
        }
    }
    for line in &mut output {
        check()?;
        *line = merge_intervals(std::mem::take(line));
    }
    Ok(output)
}
