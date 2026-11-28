//! Lossless topology conversion between jagua JSON and the paper model.

use crate::paper::geometry::{polygon, rotated_piece, sin_cos_degrees, validate_layout};
use crate::paper::{Instance, Piece, Placement, Solution};
use anyhow::{Result, bail, ensure};
use geo::BoundingRect;
use jagua_rs::io::ext_repr::{ExtLayout, ExtPlacedItem, ExtRotation, ExtShape, ExtTransformation};
use jagua_rs::probs::spp::io::ext_repr::{ExtSPInstance, ExtSPSolution};
use std::collections::HashSet;

pub fn shape_rings(shape: &ExtShape) -> Result<Vec<Vec<[f64; 2]>>> {
    let convert = |points: &[(f32, f32)]| {
        points
            .iter()
            .map(|&(x, y)| [f64::from(x), f64::from(y)])
            .collect()
    };
    match shape {
        ExtShape::Rectangle {
            x_min,
            y_min,
            width,
            height,
        } => {
            ensure!(
                width.is_finite() && height.is_finite() && *width > 0.0 && *height > 0.0,
                "rectangle dimensions must be finite and positive"
            );
            let (x, y, w, h) = (
                f64::from(*x_min),
                f64::from(*y_min),
                f64::from(*width),
                f64::from(*height),
            );
            Ok(vec![vec![[x, y], [x + w, y], [x + w, y + h], [x, y + h]]])
        }
        ExtShape::SimplePolygon(p) => Ok(vec![convert(&p.0)]),
        ExtShape::Polygon(p) => {
            let mut rings = vec![convert(&p.outer.0)];
            rings.extend(p.inner.iter().map(|ring| convert(&ring.0)));
            Ok(rings)
        }
        ExtShape::MultiPolygon(_) => {
            bail!("disconnected multipolygon items are not supported by FITS/GCDH")
        }
    }
}

fn angles(rotation: &ExtRotation) -> Result<Vec<f64>> {
    match rotation {
        ExtRotation::Discrete { angles } => {
            ensure!(
                !angles.is_empty() && angles.len() <= 4096 && angles.iter().all(|a| a.is_finite()),
                "paper methods require 1..4096 finite discrete angles"
            );
            Ok(angles.iter().map(|a| f64::from(*a)).collect())
        }
        ExtRotation::Stepped { step } => {
            ensure!(
                step.is_finite() && *step > 0.0 && *step <= 360.0,
                "rotation step must lie in (0, 360]"
            );
            let count = (360.0 / f64::from(*step)).round();
            ensure!(
                (1.0..=4096.0).contains(&count)
                    && (count * f64::from(*step) - 360.0).abs() <= 360.0 * f64::from(f32::EPSILON),
                "rotation step must divide a full turn into at most 4096 angles"
            );
            Ok((0..count as usize)
                // jagua's public format and importer use f32 angles. Keep the
                // allowed set identical after serialization (e.g. seven steps).
                .map(|i| f64::from((i as f64 * 360.0 / count) as f32))
                .collect())
        }
        ExtRotation::Continuous {} => bail!(
            "FITS/GCDH require explicit discrete or stepped rotations; continuous rotations are not discretized implicitly"
        ),
    }
}

pub fn to_paper_instance(ext: &ExtSPInstance) -> Result<Instance> {
    ensure!(
        ext.min_item_separation == 0.0,
        "FITS/GCDH implement zero-clearance strip packing; min_item_separation must be 0"
    );
    let mut pieces = Vec::new();
    let mut ids = HashSet::new();
    for item in &ext.items {
        ensure!(
            ids.insert(item.base.id),
            "duplicate item ID {}",
            item.base.id
        );
        ensure!(
            item.base.orientation.reflection_axes.is_empty(),
            "FITS/GCDH do not support reflection permissions (item {})",
            item.base.id
        );
        ensure!(
            item.base.min_quality.is_none(),
            "FITS/GCDH do not support material quality requirements (item {})",
            item.base.id
        );
        ensure!(
            item.demand > 0 && item.demand <= 10000 && pieces.len() + item.demand as usize <= 10000,
            "item demand must be positive and total demand at most 10000"
        );
        let rings = shape_rings(&item.base.shape)?;
        let piece = Piece {
            id: item.base.id.to_string(),
            vertices: rings[0].clone(),
            holes: rings[1..].to_vec(),
            angles: angles(&item.base.orientation.rotation)?,
        };
        for _ in 0..item.demand {
            pieces.push(piece.clone());
        }
    }
    let result = Instance {
        name: ext.name.clone(),
        width: f64::from(ext.strip_height),
        pieces,
    };
    result.validate()?;
    Ok(result)
}

/// Preserve external IDs and express translations about the original origin.
pub fn export_paper(
    ext: &ExtSPInstance,
    input: &Instance,
    result: &Solution,
) -> Result<ExtSPSolution> {
    ensure!(
        input == &to_paper_instance(ext)?,
        "paper input does not match external item IDs, demands, geometry or rotations"
    );
    ensure!(
        input.pieces.len() == result.positions.len(),
        "solver returned the wrong number of placements"
    );
    let ids = ext
        .items
        .iter()
        .flat_map(|item| std::iter::repeat_n(item.base.id, item.demand as usize));
    let mut placed_items = Vec::with_capacity(input.pieces.len());
    for ((piece, placement), id) in input.pieces.iter().zip(&result.positions).zip(ids) {
        let original = polygon(piece)?
            .bounding_rect()
            .expect("validated nonempty polygon")
            .min();
        let variant = rotated_piece(piece, placement.angle, 1.0)?;
        let (sin, cos) = sin_cos_degrees(placement.angle);
        let translation = (
            placement.x - variant.offset[0] - (original.x * cos - original.y * sin),
            placement.y - variant.offset[1] - (original.x * sin + original.y * cos),
        );
        ensure!(
            [translation.0, translation.1, result.length]
                .iter()
                .all(|v| v.is_finite() && v.abs() <= f64::from(f32::MAX)),
            "result is outside the external f32 coordinate range"
        );
        placed_items.push(ExtPlacedItem {
            item_id: id,
            transformation: ExtTransformation {
                reflected: false,
                rotation: placement.angle as f32,
                translation: (translation.0 as f32, translation.1 as f32),
            },
        });
    }
    let exported = ExtSPSolution {
        strip_width: result.length as f32,
        layout: ExtLayout {
            container_id: 0,
            placed_items,
            density: result.density as f32,
        },
        density: result.density as f32,
        run_time_sec: result.elapsed_seconds.floor() as u64,
    };
    // The public format stores f32 translations. A valid f64 layout can become
    // overlapping when a large input origin is cancelled by a rounded offset.
    // Reconstruct the actual serialized poses and reject lossy unsafe exports.
    let mut rounded = Vec::with_capacity(input.pieces.len());
    for (piece, placed) in input.pieces.iter().zip(&exported.layout.placed_items) {
        let transform = &placed.transformation;
        let angle = f64::from(transform.rotation);
        let origin = polygon(piece)?
            .bounding_rect()
            .expect("validated polygon")
            .min();
        let variant = rotated_piece(piece, angle, 1.0)?;
        let (sin, cos) = sin_cos_degrees(angle);
        rounded.push(Placement {
            x: origin.x * cos - origin.y * sin
                + variant.offset[0]
                + f64::from(transform.translation.0),
            y: origin.x * sin
                + origin.y * cos
                + variant.offset[1]
                + f64::from(transform.translation.1),
            angle,
        });
    }
    let checked = validate_layout(input, &rounded, f64::from(exported.strip_width), 2e-6)?;
    ensure!(
        checked.valid,
        "layout cannot be represented safely in the f32 external JSON format (input origin or scale loses placement precision)"
    );
    Ok(exported)
}
