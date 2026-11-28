//! Compact inclusive scanlines for a finite set of occupied integer cells.

use anyhow::{Result, bail, ensure};

/// A closed interval of integer coordinates. Adjacent intervals are merged.
#[derive(Clone, Copy, Debug, Eq, Hash, PartialEq)]
pub struct Interval {
    pub lo: i32,
    pub hi: i32,
}

pub(super) type Line = Vec<Interval>;

/// Explicit allocation limits; an excessive resolution is rejected, never reduced.
pub(super) const MAX_CELLS: usize = 50_000_000;
pub(super) const MAX_DIMENSION: usize = 65_536;

pub(super) fn check_dimensions(width: usize, height: usize) -> Result<()> {
    ensure!(
        width > 0 && height > 0,
        "Raster dimensions must be positive"
    );
    ensure!(
        width <= MAX_DIMENSION && height <= MAX_DIMENSION,
        "Raster dimensions exceed {MAX_DIMENSION} cells; reduce the resolution"
    );
    ensure!(
        width
            .checked_mul(height)
            .is_some_and(|area| area <= MAX_CELLS),
        "Raster grid exceeds {MAX_CELLS} cells; reduce the resolution"
    );
    Ok(())
}

pub(super) fn merge_intervals(mut intervals: Line) -> Line {
    intervals.sort_unstable_by_key(|interval| (interval.lo, interval.hi));
    let mut result: Line = Vec::with_capacity(intervals.len());
    for interval in intervals {
        match result.last_mut() {
            Some(last) if interval.lo <= last.hi + 1 => {
                last.hi = last.hi.max(interval.hi);
            }
            _ => result.push(interval),
        }
    }
    result
}

pub(super) fn interval_depth(line: &[Interval], position: i32) -> i32 {
    let index = line.partition_point(|interval| interval.hi < position);
    match line.get(index) {
        Some(interval) if interval.lo <= position => {
            // Leaving a forbidden INTEGER endpoint takes one more cell.
            (position - interval.lo + 1).min(interval.hi - position + 1)
        }
        _ => 0,
    }
}

/// An occupied-cell shape with both row and column representations.
///
/// Coordinates are relative to the lower-left corner of the original mask.
/// Empty leading rows/columns are retained; only positive trailing dimensions
/// may be trimmed by the polygon rasterizer.
#[derive(Clone, Debug, Eq, Hash, PartialEq)]
pub struct RasterShape {
    pub(crate) width: i32,
    pub(crate) height: i32,
    pub(crate) area: u64,
    pub(crate) rows: Vec<Vec<Interval>>,
    pub(crate) columns: Vec<Vec<Interval>>,
}

impl RasterShape {
    pub fn width(&self) -> i32 {
        self.width
    }
    pub fn height(&self) -> i32 {
        self.height
    }
    pub fn area(&self) -> u64 {
        self.area
    }
    pub fn rows(&self) -> &[Vec<Interval>] {
        &self.rows
    }
    pub fn columns(&self) -> &[Vec<Interval>] {
        &self.columns
    }

    pub fn from_mask(mask: &[Vec<u8>]) -> Result<Self> {
        let height = mask.len();
        let width = mask.first().map_or(0, Vec::len);
        check_dimensions(width, height)?;
        let mut rows = Vec::with_capacity(height);
        for row in mask {
            ensure!(
                row.len() == width,
                "Raster mask rows must have equal widths"
            );
            let mut intervals = Vec::new();
            let mut start = None;
            for (x, filled) in row.iter().copied().chain(std::iter::once(0)).enumerate() {
                if filled != 0 {
                    start.get_or_insert(x as i32);
                } else if let Some(lo) = start.take() {
                    intervals.push(Interval {
                        lo,
                        hi: x as i32 - 1,
                    });
                }
            }
            rows.push(intervals);
        }
        Self::from_rows(width as i32, rows)
    }

    pub(super) fn from_rows(width: i32, rows: Vec<Line>) -> Result<Self> {
        Self::from_rows_with_control(width, rows, &|| Ok(()))
    }

    pub(super) fn from_rows_with_control(
        width: i32,
        rows: Vec<Line>,
        check: &dyn Fn() -> Result<()>,
    ) -> Result<Self> {
        ensure!(width > 0, "A raster shape must have positive width");
        check_dimensions(width as usize, rows.len())?;
        let height = rows.len() as i32;
        let mut area = 0_u64;
        for row in &rows {
            check()?;
            let mut previous = -2;
            for interval in row {
                ensure!(
                    0 <= interval.lo && interval.lo <= interval.hi && interval.hi < width,
                    "Raster scanline lies outside the shape"
                );
                ensure!(
                    interval.lo > previous + 1,
                    "Raster intervals must be sorted and merged"
                );
                previous = interval.hi;
                area += (interval.hi - interval.lo + 1) as u64;
            }
        }
        if area == 0 {
            bail!("A raster shape must contain occupied cells");
        }
        let mut columns = vec![Vec::new(); width as usize];
        let mut starts = vec![None; width as usize];
        // A single row sweep constructs columns without allocating a dense mask.
        for y in 0..=height {
            check()?;
            let row: &[Interval] = rows.get(y as usize).map_or(&[], Vec::as_slice);
            let mut interval_index = 0;
            for x in 0..width {
                while interval_index < row.len() && row[interval_index].hi < x {
                    interval_index += 1;
                }
                let occupied = row.get(interval_index).is_some_and(|r| r.lo <= x);
                let start = &mut starts[x as usize];
                if occupied {
                    start.get_or_insert(y);
                } else if let Some(lo) = start.take() {
                    columns[x as usize].push(Interval { lo, hi: y - 1 });
                }
            }
        }
        Ok(Self {
            width,
            height,
            area,
            rows,
            columns,
        })
    }

    pub fn contains(&self, x: i32, y: i32) -> bool {
        if x < 0 || y < 0 || x >= self.width || y >= self.height {
            return false;
        }
        interval_depth(&self.rows[y as usize], x) > 0
    }

    pub fn to_mask(&self) -> Vec<Vec<u8>> {
        let mut mask = vec![vec![0; self.width as usize]; self.height as usize];
        for (y, row) in self.rows.iter().enumerate() {
            for interval in row {
                mask[y][interval.lo as usize..=interval.hi as usize].fill(1);
            }
        }
        mask
    }
}
