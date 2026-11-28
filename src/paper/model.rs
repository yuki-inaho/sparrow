//! Stable, UI-independent input, configuration and result types.

use anyhow::{Result, ensure};
use serde::{Deserialize, Serialize};
use std::fmt;
use std::str::FromStr;
use std::time::Duration;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Method {
    Fits,
    Gcdh,
}

impl fmt::Display for Method {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Fits => "fits",
            Self::Gcdh => "gcdh",
        })
    }
}

/// Candidate sets for the raster coordinate line search.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CandidateMode {
    /// FAST-9 corner projections and scanline endpoints.
    #[default]
    Paper,
    /// Add discrete slope changes (an extension in the supplied implementation).
    Exact,
    /// Enumerate all integer coordinates; useful as a correctness reference.
    Full,
}

impl fmt::Display for CandidateMode {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Paper => "paper",
            Self::Exact => "exact",
            Self::Full => "full",
        })
    }
}

impl FromStr for CandidateMode {
    type Err = String;
    fn from_str(value: &str) -> std::result::Result<Self, Self::Err> {
        match value {
            "paper" => Ok(Self::Paper),
            "exact" => Ok(Self::Exact),
            "full" => Ok(Self::Full),
            _ => Err(format!(
                "unknown candidate mode '{value}'; expected paper, exact or full"
            )),
        }
    }
}

/// One physical piece, with angles in degrees and coordinates in input units.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Piece {
    pub id: String,
    pub vertices: Vec<[f64; 2]>,
    #[serde(default)]
    pub holes: Vec<Vec<[f64; 2]>>,
    pub angles: Vec<f64>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Instance {
    pub name: String,
    /// Fixed dimension along y. The variable strip length is along x.
    pub width: f64,
    pub pieces: Vec<Piece>,
}

impl Instance {
    pub fn validate(&self) -> Result<()> {
        ensure!(
            self.width.is_finite() && self.width > 0.0,
            "strip width must be finite and positive"
        );
        ensure!(!self.pieces.is_empty(), "at least one piece is required");
        ensure!(
            self.pieces.len() <= 10_000,
            "at most 10000 physical pieces are supported"
        );
        for (index, piece) in self.pieces.iter().enumerate() {
            ensure!(
                !piece.angles.is_empty(),
                "piece {index} ({}) has no allowed rotations",
                piece.id
            );
            ensure!(
                piece.angles.len() <= 4096,
                "piece {index} has too many discrete rotations (limit 4096)"
            );
            ensure!(
                piece.angles.iter().all(|a| a.is_finite()),
                "piece {index} has a nonfinite rotation"
            );
            super::geometry::polygon(piece)?;
        }
        Ok(())
    }

    pub fn area(&self) -> Result<f64> {
        self.pieces.iter().map(super::geometry::piece_area).sum()
    }
}

/// Work budgets are deterministic. A time limit additionally permits an early
/// stop, in which case exact repeatability across machines is not promised.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Config {
    pub seed: u64,
    pub max_outer: usize,
    pub max_gls: usize,
    pub max_sweeps: usize,
    pub max_axis_passes: usize,
    pub max_stagnation: usize,
    pub r_dec: f64,
    pub r_inc: f64,
    pub resolution: u32,
    pub candidate_mode: CandidateMode,
    pub fast_local_search: bool,
    pub time_limit: Option<Duration>,
}

impl Default for Config {
    fn default() -> Self {
        Self {
            seed: 0,
            max_outer: 40,
            max_gls: 40,
            max_sweeps: 12,
            max_axis_passes: 64,
            max_stagnation: 200,
            r_dec: 0.02,
            r_inc: 0.005,
            resolution: 2,
            candidate_mode: CandidateMode::Paper,
            fast_local_search: true,
            time_limit: None,
        }
    }
}

impl Config {
    pub fn validate(&self) -> Result<()> {
        ensure!(
            self.max_gls > 0
                && self.max_sweeps > 0
                && self.max_axis_passes >= 2
                && self.max_stagnation > 0,
            "GLS/sweep/stagnation budgets must be positive and axis passes must be at least 2"
        );
        ensure!(
            self.r_dec.is_finite()
                && self.r_dec > 0.0
                && self.r_dec < 1.0
                && self.r_inc.is_finite()
                && self.r_inc > 0.0
                && self.r_inc < 1.0,
            "shrink and growth rates must lie strictly between 0 and 1"
        );
        ensure!(self.resolution > 0, "raster resolution must be positive");
        Ok(())
    }
}

/// Lower-left of the rotated bounding box, in the original physical units.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct Placement {
    pub x: f64,
    pub y: f64,
    pub angle: f64,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Progress {
    pub method: Method,
    pub iteration: usize,
    pub length: f64,
    pub density: f64,
    pub elapsed_seconds: f64,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct TraceEntry {
    pub iteration: usize,
    pub trial_length: f64,
    pub best_length: f64,
    pub overlap: f64,
    pub elapsed_seconds: f64,
    pub feasible: bool,
}

/// All length and area-based fields use input units, including raster results.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Solution {
    pub method: Method,
    pub positions: Vec<Placement>,
    pub initial_positions: Vec<Placement>,
    pub length: f64,
    pub initial_length: f64,
    pub lower_bound: f64,
    pub density: f64,
    pub elapsed_seconds: f64,
    pub preparation_seconds: f64,
    pub search_seconds: f64,
    pub trace: Vec<TraceEntry>,
    pub diagnostics: serde_json::Value,
}
