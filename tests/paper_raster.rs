//! Original native C++ goldens plus independent occupied-cell validation.

use std::cell::Cell;
use std::collections::HashSet;
use std::time::Duration;

use geo::{Area, BooleanOps, Coord, Rect};
use serde_json::{Value, json};
use sparrow::paper::geometry::{rotated_piece, validate_layout};
use sparrow::paper::model::{CandidateMode, Config, Instance, Piece, Solution};
use sparrow::paper::raster::{NoFitRaster, RasterShape, debug_line_search, rasterize_piece, solve};

fn golden() -> Value {
    serde_json::from_str(include_str!("fixtures/native_goldens.json")).unwrap()
}

#[test]
fn raster_nfp_matches_original_cpp_goldens() {
    let data = golden();
    for case in data["raster_geometry"].as_array().unwrap() {
        let first: Vec<Vec<u8>> = serde_json::from_value(case["first"].clone()).unwrap();
        let second: Vec<Vec<u8>> = serde_json::from_value(case["second"].clone()).unwrap();
        let first = RasterShape::from_mask(&first).unwrap();
        let second = RasterShape::from_mask(&second).unwrap();
        let nfp = NoFitRaster::new(&first, &second).unwrap();
        let reverse = NoFitRaster::new(&second, &first).unwrap();
        assert_eq!(
            json!(nfp.scanlines(0).unwrap()),
            case["rows"],
            "{} rows",
            case["name"]
        );
        assert_eq!(
            json!(nfp.scanlines(1).unwrap()),
            case["columns"],
            "{} columns",
            case["name"]
        );
        assert_eq!(
            json!(nfp.corners()),
            case["corners"],
            "{} FAST-9",
            case["name"]
        );
        for query in case["queries"].as_array().unwrap() {
            let [x, y]: [i32; 2] = serde_json::from_value(query["point"].clone()).unwrap();
            assert_eq!(
                nfp.contains(x, y),
                query["contains"].as_bool().unwrap(),
                "{} {x},{y}",
                case["name"]
            );
            assert_eq!(
                json!(nfp.depths(x, y)),
                query["depths"],
                "{} {x},{y}",
                case["name"]
            );
            assert_eq!(
                nfp.penetration(x, y),
                query["penalty"].as_i64().unwrap() as i32
            );
            assert_eq!(reverse.depths(-x, -y), nfp.depths(x, y));
        }
    }
}

#[test]
fn raster_weighted_line_modes_match_original_cpp_goldens() {
    let data = golden();
    let mut blocked = 0;
    for case in data["raster_lines"].as_array().unwrap() {
        let input = &case["input"];
        let masks: Vec<Vec<Vec<u8>>> = serde_json::from_value(input["masks"].clone()).unwrap();
        let positions: Vec<[i32; 2]> = serde_json::from_value(input["positions"].clone()).unwrap();
        let weights: Vec<f64> = serde_json::from_value(input["weights"].clone()).unwrap();
        for mode in [
            CandidateMode::Paper,
            CandidateMode::Exact,
            CandidateMode::Full,
        ] {
            let result = debug_line_search(
                &masks,
                &positions,
                input["moving"].as_u64().unwrap() as usize,
                input["length"].as_i64().unwrap() as i32,
                input["width"].as_i64().unwrap() as i32,
                input["axis"].as_u64().unwrap() as usize,
                mode,
                &weights,
            )
            .unwrap();
            let expected = &case["expected"][mode.to_string()];
            assert_eq!(
                result.coordinate,
                expected["coordinate"].as_i64().unwrap() as i32,
                "{} {mode}",
                case["name"]
            );
            assert!(
                (result.value - expected["value"].as_f64().unwrap()).abs() <= 1e-10,
                "{} {mode}",
                case["name"]
            );
            assert_eq!(
                json!(result.candidates),
                expected["candidates"],
                "{} {mode}",
                case["name"]
            );
            assert_eq!(
                result.evaluated_candidates,
                expected["evaluated_candidates"].as_u64().unwrap()
            );
            assert_eq!(
                result.integer_candidates,
                expected["integer_candidates"].as_u64().unwrap()
            );
        }
        if case["expected"]["full"]["value"].as_f64().unwrap() > 0.0 {
            blocked += 1;
        }
    }
    // These exercise actual minimization, rather than only the free-gap shortcut.
    assert_eq!(blocked, 24);
}

fn rectangle(width: f64, height: f64) -> Piece {
    Piece {
        id: "rectangle".into(),
        vertices: vec![[0., 0.], [width, 0.], [width, height], [0., height]],
        holes: Vec::new(),
        angles: vec![0.],
    }
}

#[test]
fn rasterization_keeps_thin_material_and_holes() {
    let thin = rasterize_piece(&rectangle(3.0, 0.15), 0.0, 1).unwrap();
    assert_eq!(thin.to_mask(), vec![vec![1, 1, 1]]);
    let mut frame = rectangle(6.0, 6.0);
    frame.holes = vec![vec![[1., 1.], [1., 5.], [5., 5.], [5., 1.]]];
    let shape = rasterize_piece(&frame, 0.0, 1).unwrap();
    assert_eq!(shape.area(), 20);
    for y in 1..5 {
        for x in 1..5 {
            assert!(!shape.contains(x, y));
        }
    }
    let inside = RasterShape::from_mask(&vec![vec![1; 3]; 3]).unwrap();
    let nfp = NoFitRaster::new(&shape, &inside).unwrap();
    assert!(!nfp.contains(2, 2));
    assert!(nfp.contains(0, 2));
}

#[test]
fn sub_overlay_precision_slivers_keep_all_positive_area_cells() {
    // Dyadic coordinates give an analytic reference independent of polygon
    // overlay quantization: 0 <= x <= 4 and x <= y <= x + 2^-35.
    let thickness = 2.0_f64.powi(-35);
    let diagonal = Piece {
        id: "tiny_diagonal".into(),
        vertices: vec![[0., 0.], [4., 4.], [4., 4. + thickness], [0., thickness]],
        holes: Vec::new(),
        angles: vec![0.],
    };
    let shape = rasterize_piece(&diagonal, 0.0, 1).unwrap();
    assert_eq!(
        shape.to_mask(),
        vec![
            vec![1, 0, 0, 0],
            vec![1, 1, 0, 0],
            vec![0, 1, 1, 0],
            vec![0, 0, 1, 1],
            vec![0, 0, 0, 1],
        ]
    );
    // The material is a positive-width frame, even though the inner and
    // outer boundary can collapse onto one global-overlay grid coordinate.
    let mut frame = rectangle(4.0, 4.0);
    frame.holes = vec![vec![
        [thickness, thickness],
        [4. - thickness, thickness],
        [4. - thickness, 4. - thickness],
        [thickness, 4. - thickness],
    ]];
    let mask = rasterize_piece(&frame, 0.0, 1).unwrap().to_mask();
    assert_eq!(
        mask,
        vec![
            vec![1, 1, 1, 1],
            vec![1, 0, 0, 1],
            vec![1, 0, 0, 1],
            vec![1, 1, 1, 1]
        ]
    );
}

#[test]
fn raster_coverage_matches_independent_per_cell_clipping() {
    let mut frame = rectangle(6.0, 6.0);
    frame.holes = vec![vec![[1., 1.], [1., 5.], [5., 5.], [5., 1.]]];
    let elbow = Piece {
        id: "elbow".into(),
        vertices: vec![[0., 0.], [4., 0.], [4., 1.], [1., 1.], [1., 4.], [0., 4.]],
        holes: Vec::new(),
        angles: vec![0.],
    };
    for piece in [frame, elbow, rectangle(3.0, 0.15)] {
        for angle in [0., 15., 45., 90., 137., 180., 270.] {
            for resolution in [1, 2] {
                let shape = rasterize_piece(&piece, angle, resolution).unwrap();
                let polygon = rotated_piece(&piece, angle, f64::from(resolution))
                    .unwrap()
                    .polygon;
                for y in 0..shape.height() {
                    for x in 0..shape.width() {
                        let cell = Rect::new(
                            Coord {
                                x: f64::from(x),
                                y: f64::from(y),
                            },
                            Coord {
                                x: f64::from(x + 1),
                                y: f64::from(y + 1),
                            },
                        )
                        .to_polygon();
                        let occupied = polygon.intersection(&cell).unsigned_area() > 0.0;
                        assert_eq!(
                            shape.contains(x, y),
                            occupied,
                            "{} angle={angle} resolution={resolution} cell={x},{y}",
                            piece.id
                        );
                    }
                }
            }
        }
    }
}

fn five_rectangles() -> Instance {
    Instance {
        name: "five_rectangles".into(),
        width: 5.0,
        pieces: (0..5)
            .map(|i| Piece {
                id: format!("r{i}"),
                ..rectangle(3.0, 2.0)
            })
            .collect(),
    }
}

fn short_config() -> Config {
    Config {
        seed: 41,
        resolution: 1,
        max_outer: 3,
        max_gls: 4,
        max_sweeps: 4,
        r_dec: 0.2,
        candidate_mode: CandidateMode::Exact,
        ..Config::default()
    }
}

fn assert_independent_cell_feasibility(solution: &Solution) {
    let mut occupied = HashSet::new();
    let diagnostics = &solution.diagnostics;
    let length = diagnostics["length_px"].as_i64().unwrap();
    let width = diagnostics["width_px"].as_i64().unwrap();
    let shapes = diagnostics["raster_shapes"].as_array().unwrap();
    for position in diagnostics["raster_positions"].as_array().unwrap() {
        let shape = &shapes[position["shape"].as_u64().unwrap() as usize];
        for (y, row) in shape["rows"].as_array().unwrap().iter().enumerate() {
            for interval in row.as_array().unwrap() {
                let lo = interval[0].as_i64().unwrap();
                let hi = interval[1].as_i64().unwrap();
                for x in lo..=hi {
                    let cell = (
                        x + position["x"].as_i64().unwrap(),
                        y as i64 + position["y"].as_i64().unwrap(),
                    );
                    assert!(cell.0 >= 0 && cell.0 < length && cell.1 >= 0 && cell.1 < width);
                    assert!(occupied.insert(cell), "Overlapping occupied cell {cell:?}");
                }
            }
        }
    }
}

#[test]
fn solver_retains_feasible_incumbent_updates_weights_and_repeats() {
    let instance = five_rectangles();
    let config = short_config();
    let mut updates = Vec::new();
    let first = solve(
        &instance,
        &config,
        &mut |p| updates.push(p.clone()),
        &|| false,
    )
    .unwrap();
    let second = solve(&instance, &config, &mut |_| {}, &|| false).unwrap();
    assert_eq!(first.positions, second.positions);
    assert_eq!(first.length, second.length);
    assert!(first.length <= first.initial_length);
    assert!(first.length >= first.lower_bound);
    assert!(first.density > 0.0 && first.density <= 1.0);
    assert_independent_cell_feasibility(&first);
    assert!(
        validate_layout(&instance, &first.positions, first.length, 1e-9)
            .unwrap()
            .valid
    );
    assert!(
        validate_layout(
            &instance,
            &first.initial_positions,
            first.initial_length,
            1e-9
        )
        .unwrap()
        .valid
    );
    assert!(
        first.diagnostics["counters"]["alpha_updates"]
            .as_u64()
            .unwrap()
            > 0
    );
    assert!(first.diagnostics["maximum_alpha"].as_f64().unwrap() > 1.0);
    assert_eq!(first.diagnostics["unique_masks"], 1);
    assert_eq!(first.diagnostics["nfp_builds"], 1);
    assert_eq!(updates.len(), first.trace.len());
    for pair in first.trace.windows(2) {
        assert!(pair[1].best_length <= pair[0].best_length);
    }
}

#[test]
fn all_candidate_modes_produce_valid_layouts() {
    let instance = five_rectangles();
    for mode in [
        CandidateMode::Paper,
        CandidateMode::Exact,
        CandidateMode::Full,
    ] {
        let config = Config {
            candidate_mode: mode,
            ..short_config()
        };
        let solution = solve(&instance, &config, &mut |_| {}, &|| false).unwrap();
        assert_independent_cell_feasibility(&solution);
        assert_eq!(solution.diagnostics["candidate_mode"], json!(mode));
    }
}

#[test]
fn zero_optimization_time_returns_constructed_feasible_layout() {
    let config = Config {
        time_limit: Some(Duration::ZERO),
        ..short_config()
    };
    let solution = solve(&five_rectangles(), &config, &mut |_| {}, &|| false).unwrap();
    assert_eq!(solution.positions, solution.initial_positions);
    assert_eq!(solution.trace.len(), 1);
    assert_eq!(solution.diagnostics["stop_reason"], "time_limit");
    assert_independent_cell_feasibility(&solution);
}

#[test]
fn cancellation_before_construction_errors_and_afterward_returns_incumbent() {
    let config = short_config();
    assert!(solve(&five_rectangles(), &config, &mut |_| {}, &|| true).is_err());
    let cancelled = Cell::new(false);
    let solution = solve(
        &five_rectangles(),
        &config,
        &mut |_| cancelled.set(true),
        &|| cancelled.get(),
    )
    .unwrap();
    assert_eq!(solution.diagnostics["stop_reason"], "cancelled");
    assert_eq!(solution.positions, solution.initial_positions);
    assert_independent_cell_feasibility(&solution);
}

#[test]
fn invalid_resolution_width_masks_and_excessive_grids_are_rejected() {
    assert!(rasterize_piece(&rectangle(1.0, 1.0), 0.0, 0).is_err());
    assert!(rasterize_piece(&rectangle(1.0, 1.0), 0.0, 100_000).is_err());
    assert!(RasterShape::from_mask(&[vec![1], vec![1, 1]]).is_err());
    assert!(RasterShape::from_mask(&[vec![0]]).is_err());
    let instance = Instance {
        width: 1.0,
        ..five_rectangles()
    };
    assert!(
        solve(&instance, &short_config(), &mut |_| {}, &|| false)
            .unwrap_err()
            .to_string()
            .contains("cannot fit")
    );
}
