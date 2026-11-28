//! Cross-language golden values come from the supplied C++ shared library.
use geo::{Area, BooleanOps, Coord, MapCoords};
use serde::Deserialize;
use sparrow::paper::geometry::{rotated_piece, validate_layout};
use sparrow::paper::model::{Config, Instance, Piece};
use sparrow::paper::nfp::{Nfp, Obstacle, minimize_line, minkowski_nfp};

type Rings = Vec<Vec<[f64; 2]>>;

#[derive(Deserialize)]
struct GeometryCase {
    name: String,
    rings: Rings,
    queries: Vec<Query>,
}
#[derive(Deserialize)]
struct Query {
    point: [f64; 2],
    depths: [f64; 3],
}
#[derive(Deserialize)]
struct LineInput {
    rings: Vec<Rings>,
    offsets: Vec<[f64; 2]>,
    weights: Vec<f64>,
    axis: usize,
    fixed: f64,
    lower: f64,
    upper: f64,
    current: f64,
}
#[derive(Deserialize)]
struct LineCase {
    name: String,
    input: LineInput,
    position: f64,
    score: f64,
}
#[derive(Deserialize)]
struct Goldens {
    continuous_geometry: Vec<GeometryCase>,
    continuous_lines: Vec<LineCase>,
}

fn goldens() -> Goldens {
    serde_json::from_str(include_str!("fixtures/native_goldens.json")).unwrap()
}

#[test]
fn continuous_depths_match_original_cpp_goldens() {
    let mut count = 0;
    for case in goldens().continuous_geometry {
        let nfp = Nfp::new(&case.rings).unwrap();
        for query in case.queries {
            let d = nfp.depths(query.point[0], query.point[1]);
            for (actual, expected) in [d[0], d[1], nfp.penalty(query.point[0], query.point[1])]
                .into_iter()
                .zip(query.depths)
            {
                assert!(
                    (actual - expected).abs() <= 1e-8,
                    "{} at {:?}: {actual} != {expected}",
                    case.name,
                    query.point
                );
            }
            count += 1;
        }
    }
    assert_eq!(count, 20);
}

#[test]
fn continuous_line_search_matches_original_cpp_goldens() {
    let mut count = 0;
    for case in goldens().continuous_lines {
        let p = case.input;
        let nfps = p
            .rings
            .iter()
            .map(|r| Nfp::new(r).unwrap())
            .collect::<Vec<_>>();
        let obstacles = nfps
            .iter()
            .zip(p.offsets)
            .zip(p.weights)
            .map(|((nfp, offset), weight)| Obstacle {
                nfp,
                offset,
                weight,
            })
            .collect::<Vec<_>>();
        let actual = minimize_line(
            &obstacles, p.axis, p.fixed, p.lower, p.upper, p.current, false,
        )
        .unwrap();
        assert!(
            (actual.position - case.position).abs() <= 1e-8,
            "{} position: {} != {}",
            case.name,
            actual.position,
            case.position
        );
        assert!(
            (actual.score - case.score).abs() <= 1e-8,
            "{} score: {} != {}",
            case.name,
            actual.score,
            case.score
        );
        count += 1;
    }
    assert_eq!(count, 6);
}

fn rectangle(w: f64, h: f64) -> Piece {
    Piece {
        id: "rectangle".into(),
        vertices: vec![[0., 0.], [w, 0.], [w, h], [0., h]],
        holes: vec![],
        angles: vec![0.],
    }
}

fn concave() -> Piece {
    Piece {
        id: "L".into(),
        vertices: vec![[0., 0.], [4., 0.], [4., 1.], [1., 1.], [1., 4.], [0., 4.]],
        holes: vec![],
        angles: vec![0., 90., 180., 270.],
    }
}

fn frame() -> Piece {
    let mut p = rectangle(8., 8.);
    p.id = "frame".into();
    p.holes = vec![vec![[2., 2.], [6., 2.], [6., 6.], [2., 6.]]];
    p
}

#[test]
fn nfp_preserves_concavity_holes_and_contact() {
    let b = rotated_piece(&rectangle(1., 1.), 0., 1.).unwrap();
    let a = rotated_piece(&concave(), 0., 1.).unwrap();
    let nfp = minkowski_nfp(&a.polygon, &b.polygon).unwrap();
    assert_eq!(nfp.penalty(1.5, 1.5), 0.);
    assert!((nfp.penalty(0.5, 2.) - 0.5).abs() < 1e-7);
    let a = rotated_piece(&frame(), 0., 1.).unwrap();
    let nfp = minkowski_nfp(&a.polygon, &b.polygon).unwrap();
    assert_eq!(nfp.penalty(3., 3.), 0.);
    assert!((nfp.penalty(1.5, 3.) - 0.5).abs() < 1e-7);
    let a = rotated_piece(&rectangle(4., 3.), 0., 1.).unwrap();
    let nfp = minkowski_nfp(&a.polygon, &b.polygon).unwrap();
    assert_eq!(nfp.penalty(4., 1.), 0.);
}

#[test]
fn nfp_matches_independent_polygon_intersection_away_from_boundary() {
    let b = rotated_piece(
        &Piece {
            id: "triangle".into(),
            vertices: vec![[0., 0.], [1.6, 0.2], [0.9, 1.3]],
            holes: vec![],
            angles: vec![0.],
        },
        0.,
        1.,
    )
    .unwrap();
    for piece in [rectangle(4., 3.), concave(), frame()] {
        let a = rotated_piece(&piece, 0., 1.).unwrap();
        let nfp = minkowski_nfp(&a.polygon, &b.polygon).unwrap();
        let reverse = minkowski_nfp(&b.polygon, &a.polygon).unwrap();
        for ix in 0..15 {
            for iy in 0..15 {
                let x = -1.73 + ix as f64 * 0.73;
                let y = -1.81 + iy as f64 * 0.69;
                let moved = b.polygon.map_coords(|c| Coord {
                    x: c.x + x,
                    y: c.y + y,
                });
                let area = a.polygon.intersection(&moved).unsigned_area();
                let depth = nfp.penalty(x, y);
                assert_eq!(
                    depth > 1e-7,
                    area > 1e-7,
                    "{} at {x},{y}: depth={depth}, area={area}",
                    piece.id
                );
                assert!((depth - reverse.penalty(-x, -y)).abs() < 2e-6);
            }
        }
    }
}

#[test]
fn fits_returns_reproducible_feasible_incumbent() {
    let input = Instance {
        name: "concave-packing".into(),
        width: 6.,
        pieces: vec![concave(), concave(), rectangle(2., 3.), rectangle(1., 2.)],
    };
    let config = Config {
        seed: 13,
        max_outer: 5,
        max_gls: 4,
        max_sweeps: 3,
        ..Config::default()
    };
    let first = sparrow::paper::fits::solve(&input, &config, &mut |_| {}, &|| false).unwrap();
    let second = sparrow::paper::fits::solve(&input, &config, &mut |_| {}, &|| false).unwrap();
    assert_eq!(first.positions, second.positions);
    assert_eq!(first.length, second.length);
    assert!(first.length <= first.initial_length + 1e-8);
    assert!(
        validate_layout(&input, &first.positions, first.length, 1e-8)
            .unwrap()
            .valid
    );
    assert!(
        validate_layout(&input, &first.initial_positions, first.initial_length, 1e-8)
            .unwrap()
            .valid
    );
}

#[test]
fn fits_initial_construction_handles_holes() {
    let input = Instance {
        name: "hole-packing".into(),
        width: 8.,
        pieces: vec![frame(), rectangle(2., 2.)],
    };
    let config = Config {
        max_outer: 0,
        ..Config::default()
    };
    let output = sparrow::paper::fits::solve(&input, &config, &mut |_| {}, &|| false).unwrap();
    assert!(
        validate_layout(&input, &output.positions, output.length, 1e-8)
            .unwrap()
            .valid
    );
    assert_eq!(output.trace.len(), 1);
}

#[test]
fn fits_cancellation_before_initial_solution_is_explicit() {
    let input = Instance {
        name: "cancel".into(),
        width: 3.,
        pieces: vec![rectangle(1., 1.)],
    };
    let error =
        sparrow::paper::fits::solve(&input, &Config::default(), &mut |_| {}, &|| true).unwrap_err();
    assert!(error.to_string().contains("cancel"));
}

#[test]
fn invalid_line_search_is_rejected() {
    assert!(minimize_line(&[], 2, 0., 0., 1., 0., false).is_err());
    assert!(minimize_line(&[], 0, 0., 2., 1., 0., false).is_err());
}

#[test]
fn mao_union_does_not_lose_the_regression_region() {
    // This polygon is the CC0 Mao input supplied with the reference project.
    // The original GEOS floating union once omitted a 43.0343-area cell region.
    let piece = Piece {
        id: "mao-piece0".into(),
        vertices: vec![
            [0.25098039215686274, 2.8862745098039215],
            [11.996862745098039, 2.836078431372549],
            [18.24627450980392, 0.5270588235294117],
            [21.48392156862745, 1.104313725490196],
            [23.341176470588234, 1.1796078431372548],
            [26.327843137254902, 0.0],
            [27.532549019607842, 7.40392156862745],
            [27.055686274509803, 9.938823529411764],
            [0.0, 10.214901960784314],
        ],
        holes: vec![],
        angles: vec![0., 90., 180., 270.],
    };
    let fixed = rotated_piece(&piece, 270., 1.).unwrap();
    let moving = rotated_piece(&piece, 90., 1.).unwrap();
    let nfp = minkowski_nfp(&fixed.polygon, &moving.polygon).unwrap();
    let (x, y) = (-0.05981931571113819, 23.142889055708032);
    let translated = moving.polygon.map_coords(|c| Coord {
        x: c.x + x,
        y: c.y + y,
    });
    let area = fixed.polygon.intersection(&translated).unsigned_area();
    assert!((area - 17.765416883448854).abs() < 1e-5);
    assert!(nfp.contains(x, y));
    assert!((nfp.penalty(x, y) - 4.0377859476).abs() < 1e-5);
    assert!(nfp.reflected().contains(-x, -y));
}

#[test]
fn fits_zero_optimization_budget_keeps_valid_initial_layout() {
    let input = Instance {
        name: "zero-time".into(),
        width: 6.,
        pieces: vec![concave(), concave()],
    };
    let config = Config {
        time_limit: Some(std::time::Duration::ZERO),
        ..Config::default()
    };
    let output = sparrow::paper::fits::solve(&input, &config, &mut |_| {}, &|| false).unwrap();
    assert_eq!(output.positions, output.initial_positions);
    assert_eq!(output.trace.len(), 1);
    assert_eq!(output.diagnostics["stop_reason"], "time_budget");
    assert!(
        validate_layout(&input, &output.positions, output.length, 1e-8)
            .unwrap()
            .valid
    );
}

#[test]
fn fits_cancellation_after_initial_layout_keeps_feasible_incumbent() {
    let input = Instance {
        name: "cancel-after-initial".into(),
        width: 6.,
        pieces: vec![concave(), concave()],
    };
    let cancelled = std::cell::Cell::new(false);
    let output = sparrow::paper::fits::solve(
        &input,
        &Config::default(),
        &mut |_| cancelled.set(true),
        &|| cancelled.get(),
    )
    .unwrap();
    assert_eq!(output.positions, output.initial_positions);
    assert_eq!(output.diagnostics["stop_reason"], "cancelled");
    assert!(
        validate_layout(&input, &output.positions, output.length, 1e-8)
            .unwrap()
            .valid
    );
}

#[test]
fn fits_rejects_unfittable_orientation_and_invalid_budgets() {
    let input = Instance {
        name: "too-high".into(),
        width: 1.,
        pieces: vec![rectangle(1., 2.)],
    };
    let error = sparrow::paper::fits::solve(&input, &Config::default(), &mut |_| {}, &|| false)
        .unwrap_err();
    assert!(error.to_string().contains("fits the strip width"));
    let invalid = Config {
        max_axis_passes: 0,
        ..Config::default()
    };
    assert!(sparrow::paper::fits::solve(&input, &invalid, &mut |_| {}, &|| false).is_err());
}

#[test]
fn fits_real_input_constructions_are_valid() {
    for name in ["fu", "mao", "swim"] {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join(format!("data/input/{name}.json"));
        let (external, _) = sparrow::util::io::read_spp_input(&path).unwrap();
        let input = sparrow::solver::adapter::to_paper_instance(&external).unwrap();
        let config = Config {
            max_outer: 1,
            max_gls: 2,
            max_sweeps: 2,
            ..Config::default()
        };
        let result = sparrow::paper::fits::solve(&input, &config, &mut |_| {}, &|| false)
            .unwrap_or_else(|error| panic!("{name}: {error:#}"));
        assert!(
            validate_layout(&input, &result.positions, result.length, 1e-8)
                .unwrap()
                .valid,
            "{name}"
        );
    }
}
