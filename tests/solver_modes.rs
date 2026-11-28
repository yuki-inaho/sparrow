use jagua_rs::probs::spp::io::ext_repr::ExtSPInstance;
use serde_json::json;
use sparrow::paper::geometry::{placed_polygon, validate_layout};
use sparrow::solver::{Algorithm, SolverConfig, adapter, solve, write_result};
use sparrow::util::listener::DummySolListener;
use sparrow::util::terminator::BasicTerminator;

fn input() -> ExtSPInstance {
    serde_json::from_value(json!({
        "name":"nonzero_origin", "strip_height":4,
        "items":[
            {"id":17,"demand":2,"orientation":{"rotation":{"mode":"discrete","angles":[90]}},
             "shape":{"type":"rectangle","data":{"x_min":-3,"y_min":2,"width":2,"height":4}}},
            {"id":42,"demand":1,"orientation":{"rotation":{"mode":"stepped","step":90}},
             "shape":{"type":"simple_polygon","data":[[1,1],[3,1],[1,3]]}}
        ]
    }))
    .unwrap()
}

#[test]
fn algorithm_names_are_explicit() {
    assert_eq!("sparrow".parse::<Algorithm>().unwrap(), Algorithm::Sparrow);
    assert_eq!("fits".parse::<Algorithm>().unwrap(), Algorithm::Fits);
    assert_eq!("gcdh".parse::<Algorithm>().unwrap(), Algorithm::Gcdh);
    assert!("unknown".parse::<Algorithm>().is_err());
}

#[test]
fn adapter_preserves_demand_sparse_ids_and_stepped_angles() {
    let mapped = adapter::to_paper_instance(&input()).unwrap();
    assert_eq!(mapped.pieces.len(), 3);
    assert_eq!(mapped.pieces[0].id, "17");
    assert_eq!(mapped.pieces[2].id, "42");
    assert_eq!(mapped.pieces[2].angles, [0., 90., 180., 270.]);
}

#[test]
fn fractional_stepped_angles_survive_external_f32_serialization() {
    use sparrow::paper::{Method, Placement, Solution};
    let external: ExtSPInstance = serde_json::from_value(json!({
        "name":"seven_angles", "strip_height":2,
        "items":[{"id":3,"demand":1,
            "orientation":{"rotation":{"mode":"stepped","step":360.0/7.0}},
            "shape":{"type":"rectangle","data":{"x_min":0,"y_min":0,"width":1,"height":1}}}]
    }))
    .unwrap();
    let mapped = adapter::to_paper_instance(&external).unwrap();
    let angle = mapped.pieces[0].angles[1];
    let variant = sparrow::paper::geometry::rotated_piece(&mapped.pieces[0], angle, 1.0).unwrap();
    let length = variant.dimensions[0];
    let positions = vec![Placement {
        x: 0.0,
        y: 0.0,
        angle,
    }];
    let solved = Solution {
        method: Method::Fits,
        initial_positions: positions.clone(),
        positions,
        length,
        initial_length: length,
        lower_bound: 0.5,
        density: 1.0 / (2.0 * length),
        elapsed_seconds: 0.0,
        preparation_seconds: 0.0,
        search_seconds: 0.0,
        trace: vec![],
        diagnostics: json!({}),
    };
    let output = adapter::export_paper(&external, &mapped, &solved).unwrap();
    assert_eq!(
        f64::from(output.layout.placed_items[0].transformation.rotation),
        angle
    );
}

#[test]
fn unsupported_permissions_are_not_silently_discarded() {
    use jagua_rs::io::ext_repr::ExtRotation;
    let mut case = input();
    case.min_item_separation = 0.1;
    assert!(
        adapter::to_paper_instance(&case)
            .unwrap_err()
            .to_string()
            .contains("separation")
    );
    case.min_item_separation = 0.;
    case.items[0].base.orientation.reflection_axes.push(0.);
    assert!(adapter::to_paper_instance(&case).is_err());
    case.items[0].base.orientation.reflection_axes.clear();
    case.items[0].base.orientation.rotation = ExtRotation::Continuous {};
    assert!(
        adapter::to_paper_instance(&case)
            .unwrap_err()
            .to_string()
            .contains("continuous")
    );
    case.items[0].base.orientation.rotation = ExtRotation::Stepped { step: 70. };
    assert!(adapter::to_paper_instance(&case).is_err());
}

#[test]
fn both_paper_modes_export_about_the_original_origin() {
    use geo::{Area, BooleanOps, Coord, MapCoords};
    for algorithm in [Algorithm::Fits, Algorithm::Gcdh] {
        let external = input();
        let mapped = adapter::to_paper_instance(&external).unwrap();
        let mut config = SolverConfig {
            algorithm,
            ..Default::default()
        };
        config.paper.max_outer = 3;
        let result = solve(
            &external,
            None,
            &config,
            &mut DummySolListener,
            &mut BasicTerminator::new(),
        )
        .unwrap();
        assert_eq!(
            result
                .output
                .solution
                .layout
                .placed_items
                .iter()
                .map(|p| p.item_id)
                .collect::<Vec<_>>(),
            [17, 17, 42]
        );
        let paper = result.paper_result.as_ref().unwrap();
        assert!(
            validate_layout(&mapped, &paper.positions, paper.length, 1e-7)
                .unwrap()
                .valid
        );
        for ((piece, pose), exported) in mapped
            .pieces
            .iter()
            .zip(&paper.positions)
            .zip(&result.output.solution.layout.placed_items)
        {
            let expected = placed_polygon(piece, pose).unwrap();
            let tr = &exported.transformation;
            let (sin, cos) = sparrow::paper::geometry::sin_cos_degrees(f64::from(tr.rotation));
            let actual = sparrow::paper::geometry::polygon(piece)
                .unwrap()
                .map_coords(|c| Coord {
                    x: c.x * cos - c.y * sin + f64::from(tr.translation.0),
                    y: c.x * sin + c.y * cos + f64::from(tr.translation.1),
                });
            assert!(actual.xor(&expected).unsigned_area() < 1e-5);
        }
        let reparsed: sparrow::util::io::ExtSPOutput =
            serde_json::from_str(&serde_json::to_string(&result.output).unwrap()).unwrap();
        assert_eq!(reparsed.solution.layout.placed_items.len(), 3);
        assert!(
            solve(
                &external,
                Some(&reparsed.solution),
                &config,
                &mut DummySolListener,
                &mut BasicTerminator::new()
            )
            .is_err()
        );
    }
}

#[test]
fn holes_pass_through_the_paper_application_boundary() {
    let external: ExtSPInstance = serde_json::from_value(json!({
        "name":"frame","strip_height":6,"items":[
            {"id":5,"demand":1,"orientation":{"rotation":{"mode":"discrete","angles":[0]}},
             "shape":{"type":"polygon","data":{"outer":[[0,0],[6,0],[6,6],[0,6]],"inner":[[[1,1],[5,1],[5,5],[1,5]]]}}},
            {"id":9,"demand":1,"orientation":{"rotation":{"mode":"discrete","angles":[0]}},
             "shape":{"type":"rectangle","data":{"x_min":0,"y_min":0,"width":2,"height":2}}}
        ]
    })).unwrap();
    let paper = adapter::to_paper_instance(&external).unwrap();
    assert_eq!(paper.pieces[0].holes.len(), 1);
    assert_eq!(paper.area().unwrap(), 24.);
    for algorithm in [Algorithm::Fits, Algorithm::Gcdh] {
        let mut config = SolverConfig {
            algorithm,
            ..Default::default()
        };
        config.paper.max_outer = 2;
        let result = solve(
            &external,
            None,
            &config,
            &mut DummySolListener,
            &mut BasicTerminator::new(),
        )
        .unwrap();
        let directory = std::env::temp_dir().join(format!(
            "sparrow-export-{}-{algorithm}-{}",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        write_result(&result, &directory).unwrap();
        let svg = std::fs::read_to_string(directory.join("final_frame.svg")).unwrap();
        assert!(svg.contains("evenodd"));
        assert!(directory.join("final_frame.paper.json").exists());
        std::fs::remove_dir_all(directory).unwrap();
    }
}

#[test]
fn unsafe_f32_translation_rounding_is_rejected() {
    let external: ExtSPInstance = serde_json::from_value(json!({
        "name":"large_origin","strip_height":2,"items":[
            {"id":7,"demand":2,"orientation":{"rotation":{"mode":"discrete","angles":[0]}},
             "shape":{"type":"rectangle","data":{"x_min":100000000,"y_min":0,"width":2,"height":2}}}
        ]
    }))
    .unwrap();
    let mut config = SolverConfig {
        algorithm: Algorithm::Fits,
        ..Default::default()
    };
    config.paper.max_outer = 0;
    let result = solve(
        &external,
        None,
        &config,
        &mut DummySolListener,
        &mut BasicTerminator::new(),
    );
    let error = match result {
        Ok(_) => panic!("unsafe f32 output was accepted"),
        Err(error) => error,
    };
    assert!(error.to_string().contains("f32 external JSON"), "{error:#}");
}

#[test]
fn export_rejects_external_demand_mismatch() {
    let external = input();
    let mapped = adapter::to_paper_instance(&external).unwrap();
    let mut config = SolverConfig {
        algorithm: Algorithm::Fits,
        ..Default::default()
    };
    config.paper.max_outer = 0;
    let result = solve(
        &external,
        None,
        &config,
        &mut DummySolListener,
        &mut BasicTerminator::new(),
    )
    .unwrap();
    let mut changed = external.clone();
    changed.items[0].demand = 1;
    let error = adapter::export_paper(&changed, &mapped, result.paper_result.as_ref().unwrap())
        .err()
        .unwrap();
    assert!(error.to_string().contains("does not match external"));
}
