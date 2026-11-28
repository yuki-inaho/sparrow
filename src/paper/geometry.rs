//! Polygon validation, rotation and independent final-layout checks.
//!
//! Validation uses polygon intersection area, not the directional penetration
//! objective used by either search backend.

use super::model::{Instance, Piece, Placement};
use anyhow::{Context, Result, ensure};
use geo::{Area, BooleanOps, BoundingRect, Coord, LineString, MapCoords, Polygon, Validation};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug)]
pub struct Variant {
    pub polygon: Polygon<f64>,
    pub dimensions: [f64; 2],
    /// Rotated bounding-box minimum relative to the normalized input origin.
    pub offset: [f64; 2],
    pub angle: f64,
}

fn ring(points: &[[f64; 2]], label: &str) -> Result<LineString<f64>> {
    ensure!(
        points.len() >= 3,
        "{label} must have at least three vertices"
    );
    ensure!(
        points.iter().flatten().all(|v| v.is_finite()),
        "{label} contains a nonfinite coordinate"
    );
    Ok(LineString::from(
        points.iter().map(|p| (p[0], p[1])).collect::<Vec<_>>(),
    ))
}

pub fn polygon(piece: &Piece) -> Result<Polygon<f64>> {
    let exterior = ring(&piece.vertices, &format!("piece {} exterior", piece.id))?;
    let interiors = piece
        .holes
        .iter()
        .enumerate()
        .map(|(i, p)| ring(p, &format!("piece {} hole {i}", piece.id)))
        .collect::<Result<Vec<_>>>()?;
    let result = Polygon::new(exterior, interiors);
    result
        .check_validation()
        .with_context(|| format!("invalid polygon for piece {}", piece.id))?;
    ensure!(
        result.unsigned_area().is_finite() && result.unsigned_area() > 0.0,
        "piece {} must have finite positive area",
        piece.id
    );
    Ok(result)
}

pub fn piece_area(piece: &Piece) -> Result<f64> {
    Ok(polygon(piece)?.unsigned_area())
}

/// Snap only quadrantal trigonometric roundoff, never input vertices.
pub fn sin_cos_degrees(angle: f64) -> (f64, f64) {
    let (sin, cos) = angle.rem_euclid(360.0).to_radians().sin_cos();
    let snap = |v: f64| {
        if (v - v.round()).abs() < 1e-14 {
            v.round()
        } else {
            v
        }
    };
    (snap(sin), snap(cos))
}

pub fn rotated_piece(piece: &Piece, angle: f64, scale: f64) -> Result<Variant> {
    ensure!(
        angle.is_finite() && scale.is_finite() && scale > 0.0,
        "rotation/scale must be finite and scale positive"
    );
    let original = polygon(piece)?;
    let origin = original.bounding_rect().context("empty polygon")?.min();
    let (sin, cos) = sin_cos_degrees(angle);
    let rotated = original.map_coords(|c| {
        let x = c.x - origin.x;
        let y = c.y - origin.y;
        Coord {
            x: x * cos - y * sin,
            y: x * sin + y * cos,
        }
    });
    let bbox = rotated.bounding_rect().context("empty rotated polygon")?;
    let result = rotated.map_coords(|c| Coord {
        x: (c.x - bbox.min().x) * scale,
        y: (c.y - bbox.min().y) * scale,
    });
    ensure!(
        result
            .exterior()
            .0
            .iter()
            .all(|c| c.x.is_finite() && c.y.is_finite()),
        "scaled polygon coordinates overflow"
    );
    Ok(Variant {
        polygon: result,
        dimensions: [bbox.width() * scale, bbox.height() * scale],
        offset: [bbox.min().x * scale, bbox.min().y * scale],
        angle,
    })
}

pub fn placed_polygon(piece: &Piece, placement: &Placement) -> Result<Polygon<f64>> {
    ensure!(
        placement.x.is_finite() && placement.y.is_finite() && placement.angle.is_finite(),
        "placement must be finite"
    );
    Ok(rotated_piece(piece, placement.angle, 1.0)?
        .polygon
        .map_coords(|c| Coord {
            x: c.x + placement.x,
            y: c.y + placement.y,
        }))
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct ValidationReport {
    pub valid: bool,
    pub maximum_overlap_area: f64,
    pub total_outside_area: f64,
    pub area_tolerance: f64,
    pub coordinate_tolerance: f64,
}

/// Check every piece and pair against the original polygons, retaining holes.
pub fn validate_layout(
    instance: &Instance,
    positions: &[Placement],
    length: f64,
    relative_tolerance: f64,
) -> Result<ValidationReport> {
    instance.validate()?;
    ensure!(
        length.is_finite() && length > 0.0,
        "solution length must be finite and positive"
    );
    ensure!(
        relative_tolerance.is_finite() && relative_tolerance >= 0.0,
        "validation tolerance must be finite and nonnegative"
    );
    ensure!(
        positions.len() == instance.pieces.len(),
        "placement count does not match instance"
    );
    let scale = instance.width.max(length);
    let coordinate_tolerance = relative_tolerance * scale;
    // A fixed unit-area floor would accept complete overlap after rescaling a
    // small input. Use material area, not the choice of measurement units.
    let minimum_area = instance
        .pieces
        .iter()
        .map(piece_area)
        .collect::<Result<Vec<_>>>()?
        .into_iter()
        .fold(f64::INFINITY, f64::min);
    let area_tolerance = relative_tolerance * minimum_area;
    let container = geo::Rect::new(
        Coord { x: 0.0, y: 0.0 },
        Coord {
            x: length,
            y: instance.width,
        },
    )
    .to_polygon();
    let mut polygons = Vec::with_capacity(positions.len());
    let mut inside = true;
    let mut outside = 0.0;
    for (piece, placement) in instance.pieces.iter().zip(positions) {
        ensure!(
            piece.angles.iter().any(|angle| {
                let delta = (placement.angle - angle).rem_euclid(360.0);
                delta.min(360.0 - delta) <= 1e-8
            }),
            "piece {} has an unauthorized rotation",
            piece.id
        );
        let poly = placed_polygon(piece, placement)?;
        let bounds = poly.bounding_rect().context("empty placed polygon")?;
        inside &= bounds.min().x >= -coordinate_tolerance
            && bounds.min().y >= -coordinate_tolerance
            && bounds.max().x <= length + coordinate_tolerance
            && bounds.max().y <= instance.width + coordinate_tolerance;
        let piece_outside = poly.difference(&container).unsigned_area();
        inside &= piece_outside <= relative_tolerance * poly.unsigned_area();
        outside += piece_outside;
        polygons.push(poly);
    }
    let mut maximum_overlap_area: f64 = 0.0;
    for (i, first) in polygons.iter().enumerate() {
        for second in &polygons[i + 1..] {
            maximum_overlap_area =
                maximum_overlap_area.max(first.intersection(second).unsigned_area());
        }
    }
    Ok(ValidationReport {
        valid: inside && maximum_overlap_area <= area_tolerance,
        maximum_overlap_area,
        total_outside_area: outside,
        area_tolerance,
        coordinate_tolerance,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn square() -> Piece {
        Piece {
            id: "square".into(),
            vertices: vec![[2., 3.], [4., 3.], [4., 5.], [2., 5.]],
            holes: vec![],
            angles: vec![0., 90.],
        }
    }

    #[test]
    fn rotation_normalizes_bbox_and_preserves_area() {
        let variant = rotated_piece(&square(), 90., 2.).unwrap();
        assert_eq!(variant.dimensions, [4., 4.]);
        assert!((variant.polygon.unsigned_area() - 16.).abs() < 1e-12);
    }

    #[test]
    fn holes_are_material_voids() {
        let mut p = square();
        p.holes = vec![vec![[2.5, 3.5], [3.5, 3.5], [3.5, 4.5], [2.5, 4.5]]];
        assert_eq!(piece_area(&p).unwrap(), 3.);
    }

    #[test]
    fn bow_tie_is_rejected_without_repair() {
        let mut p = square();
        p.vertices = vec![[0., 0.], [2., 2.], [0., 2.], [2., 0.]];
        assert!(polygon(&p).is_err());
    }

    #[test]
    fn contact_is_valid_but_positive_overlap_is_not() {
        let input = Instance {
            name: "contact".into(),
            width: 2.,
            pieces: vec![square(), square()],
        };
        let mut poses = vec![
            Placement {
                x: 0.,
                y: 0.,
                angle: 0.,
            },
            Placement {
                x: 2.,
                y: 0.,
                angle: 0.,
            },
        ];
        assert!(validate_layout(&input, &poses, 4., 1e-9).unwrap().valid);
        poses[1].x = 1.5;
        assert!(!validate_layout(&input, &poses, 4., 1e-9).unwrap().valid);
    }

    #[test]
    fn validation_does_not_accept_overlap_after_unit_rescaling() {
        for side in [1.0, 1e-4, 1e-8] {
            let piece = Piece {
                id: "scaled".into(),
                vertices: vec![[0., 0.], [side, 0.], [side, side], [0., side]],
                holes: vec![],
                angles: vec![0.],
            };
            let input = Instance {
                name: "scaled".into(),
                width: side,
                pieces: vec![piece.clone(), piece],
            };
            let identical = vec![
                Placement {
                    x: 0.,
                    y: 0.,
                    angle: 0.
                };
                2
            ];
            let report = validate_layout(&input, &identical, 2. * side, 1e-7).unwrap();
            assert!(
                !report.valid,
                "complete overlap was accepted at scale {side}"
            );
        }
    }
}
