//! Positive-area cell coverage without quantizing the polygon onto an overlay grid.

use anyhow::{Result, ensure};
use geo::kernels::{Kernel, Orientation, RobustKernel};
use geo::{Coord, Line};

use super::super::geometry::rotated_piece;
use super::super::model::Piece;
use super::shape::{Interval, RasterShape, check_dimensions};

/// Occupy cells whose open interiors meet polygon material with positive area.
///
/// A cell with no polygon boundary in its interior is either entirely material
/// or entirely void; a scanline through its center distinguishes these cases.
/// Every nonzero polygon boundary segment crossing the cell's open interior
/// guarantees positive-area material on one side. This second test preserves
/// thin representable material missed by center sampling. Boundary
/// contact alone does not mark a neighboring cell.
///
/// Robust orientation predicates are used on the input's f64 coordinates. No
/// Boolean-overlay precision grid, artificial dilation or topology repair is
/// applied. Rotation and scanline interpolation still use floating arithmetic.
pub fn rasterize_piece(piece: &Piece, angle: f64, resolution: u32) -> Result<RasterShape> {
    rasterize_with_control(piece, angle, resolution, &|| Ok(()))
}

pub(super) fn rasterize_with_control(
    piece: &Piece,
    angle: f64,
    resolution: u32,
    check: &dyn Fn() -> Result<()>,
) -> Result<RasterShape> {
    ensure!(resolution > 0, "Raster resolution must be positive");
    check()?;
    let variant = rotated_piece(piece, angle, f64::from(resolution))?;
    let width = variant.dimensions[0].ceil().max(1.0);
    let height = variant.dimensions[1].ceil().max(1.0);
    ensure!(
        width <= usize::MAX as f64 && height <= usize::MAX as f64,
        "Raster dimensions overflow"
    );
    let (width, height) = (width as usize, height as usize);
    check_dimensions(width, height)?;
    let edges = variant
        .polygon
        .exterior()
        .lines()
        .chain(
            variant
                .polygon
                .interiors()
                .iter()
                .flat_map(|ring| ring.lines()),
        )
        .collect::<Vec<_>>();
    let mut rows = Vec::with_capacity(height);
    let mut maximum_x = 0;
    let mut last_nonempty_row = 0;
    for y in 0..height {
        check()?;
        let lower_y = y as f64;
        let upper_y = lower_y + 1.0;
        let middle_y = lower_y + 0.5;
        let mut occupied = vec![false; width];
        let mut crossings = Vec::new();
        for (index, edge) in edges.iter().enumerate() {
            if index % 256 == 0 {
                check()?;
            }
            if (edge.start.y > middle_y) != (edge.end.y > middle_y) {
                let ratio = (middle_y - edge.start.y) / (edge.end.y - edge.start.y);
                crossings.push(edge.start.x + ratio * (edge.end.x - edge.start.x));
            }
        }
        crossings.sort_by(f64::total_cmp);
        ensure!(
            crossings.len() % 2 == 0,
            "Polygon {} has an odd number of raster scanline crossings",
            piece.id
        );
        for pair in crossings.as_chunks::<2>().0 {
            if pair[0] >= pair[1] {
                continue;
            }
            let first = (pair[0].floor() as i32).max(0) as usize;
            let stop = (pair[1].ceil() as i32).clamp(0, width as i32) as usize;
            if first < stop {
                occupied[first..stop].fill(true);
            }
        }
        for (index, &edge) in edges.iter().enumerate() {
            if index % 64 == 0 {
                check()?;
            }
            if edge.start.y.max(edge.end.y) <= lower_y || edge.start.y.min(edge.end.y) >= upper_y {
                continue;
            }
            let (left, right) = band_projection(edge, lower_y, upper_y);
            // A one-cell guard bounds interpolation roundoff at integer edges;
            // the robust open-cell predicate decides actual occupancy below.
            let first = ((left.floor() as i32) - 1).max(0) as usize;
            let stop = ((right.ceil() as i32) + 1).clamp(0, width as i32) as usize;
            for (x, filled) in occupied.iter_mut().enumerate().take(stop).skip(first) {
                if x % 1024 == 0 {
                    check()?;
                }
                if !*filled && crosses_open_cell(edge, x as f64, lower_y) {
                    *filled = true;
                }
            }
        }
        let mut row = Vec::new();
        let mut start = None;
        for (x, filled) in occupied
            .iter()
            .copied()
            .chain(std::iter::once(false))
            .enumerate()
        {
            if filled {
                start.get_or_insert(x as i32);
            } else if let Some(lo) = start.take() {
                row.push(Interval {
                    lo,
                    hi: x as i32 - 1,
                });
                maximum_x = maximum_x.max(x as i32);
            }
        }
        if !row.is_empty() {
            last_nonempty_row = y + 1;
        }
        rows.push(row);
    }
    ensure!(
        last_nonempty_row > 0 && maximum_x > 0,
        "Rasterization produced an empty piece {}",
        piece.id
    );
    rows.truncate(last_nonempty_row);
    RasterShape::from_rows_with_control(maximum_x, rows, check)
}

fn band_projection(edge: Line<f64>, lower: f64, upper: f64) -> (f64, f64) {
    let dy = edge.end.y - edge.start.y;
    if dy == 0.0 {
        return (edge.start.x.min(edge.end.x), edge.start.x.max(edge.end.x));
    }
    let first = ((lower - edge.start.y) / dy).clamp(0.0, 1.0);
    let second = ((upper - edge.start.y) / dy).clamp(0.0, 1.0);
    let x_first = edge.start.x + first * (edge.end.x - edge.start.x);
    let x_second = edge.start.x + second * (edge.end.x - edge.start.x);
    (x_first.min(x_second), x_first.max(x_second))
}

fn crosses_open_cell(edge: Line<f64>, left: f64, bottom: f64) -> bool {
    let right = left + 1.0;
    let top = bottom + 1.0;
    if edge.start.x.max(edge.end.x) <= left
        || edge.start.x.min(edge.end.x) >= right
        || edge.start.y.max(edge.end.y) <= bottom
        || edge.start.y.min(edge.end.y) >= top
    {
        return false;
    }
    // The supporting line crosses the open rectangle exactly when corners
    // exist on both strict sides. Together with strict x/y projection overlap,
    // this also implies overlap of the finite segment (interval Helly property).
    let mut clockwise = false;
    let mut counter_clockwise = false;
    for corner in [
        Coord { x: left, y: bottom },
        Coord {
            x: right,
            y: bottom,
        },
        Coord { x: right, y: top },
        Coord { x: left, y: top },
    ] {
        match RobustKernel::orient2d(edge.start, edge.end, corner) {
            Orientation::Clockwise => clockwise = true,
            Orientation::CounterClockwise => counter_clockwise = true,
            Orientation::Collinear => {}
        }
    }
    clockwise && counter_clockwise
}
