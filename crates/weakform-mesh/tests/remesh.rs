//! Meshes that are made anew for sizes that depend on the place and direction.

use std::time::Instant;

use weakform_geometry::Sketch;
use weakform_geometry::vector::{norm, sub};
use weakform_mesh::{
    Mesh, MeshOptions, Metric, Point, box_mesh, count_cells, edge_length, mesh_sketch, mesh_solid,
    rectangle_mesh,
};
use weakform_solids::{block, cylinder, difference, sphere};

struct Report {
    /// The number of cells relative to the predicted one.
    count: f64,
    lowest_quality: f64,
    /// Parts of the edges with lengths outside of 1/2 to 2, and outside of 1/1.5 to 1.5.
    bad: f64,
    unusual: f64,
}

fn measure(mesh: &Mesh) -> f64 {
    (0..mesh.cell_count()).map(|c| mesh.cell_measure(c)).sum()
}

/// Remeshes and compares the edges and cells with the metric.
fn remesh(mesh: &Mesh, metric: impl Fn(Point) -> Metric) -> (Mesh, Report) {
    let mut metrics: Vec<Metric> = mesh.vertices().iter().map(|&p| metric(p)).collect();
    mesh.limit_metrics(&mut metrics, 0.5);
    let expected = count_cells(mesh, &metrics);
    let start = Instant::now();
    let new = mesh.remeshed(&metrics);
    let time = start.elapsed().as_secs_f64();
    let lengths: Vec<f64> = new
        .edges()
        .iter()
        .map(|&[a, b]| {
            let [a, b] = [a, b].map(|v| new.vertices()[v]);
            edge_length(sub(b, a), &metric(a), &metric(b))
        })
        .collect();
    let part = |limit: f64| {
        let outside = lengths.iter().filter(|&&l| l > limit || l < 1.0 / limit);
        outside.count() as f64 / lengths.len() as f64
    };
    let qualities = (0..new.cell_count()).map(|cell| {
        let points = new.cell_points(cell);
        let count = new.dimension() + 1;
        let center =
            (0..3).map(|i| points[..count].iter().map(|p| p[i]).sum::<f64>() / count as f64);
        let center: Vec<f64> = center.collect();
        let metric = metric([center[0], center[1], center[2]]);
        let mut squares = 0.0;
        for i in 0..count {
            for j in 0..i {
                squares += metric.length(sub(points[i], points[j])).powi(2);
            }
        }
        let edges = (count * (count - 1) / 2) as f64;
        let volume = 6.0 * weakform_mesh::signed_volume(points) * metric.determinant().sqrt();
        if count == 4 {
            volume * std::f64::consts::SQRT_2 / (squares / edges).powf(1.5)
        } else {
            volume * 2.0 / 3f64.sqrt() / (squares / edges)
        }
    });
    let mut qualities: Vec<f64> = qualities.collect();
    qualities.sort_by(f64::total_cmp);
    let report = Report {
        count: new.cell_count() as f64 / expected,
        lowest_quality: qualities[0],
        bad: part(2.0),
        unusual: part(1.5),
    };
    println!(
        "{} -> {} cells ({expected:.0} expected) in {time:.2} s, quality {:.3} (1 %: {:.3}, mean {:.3}), edges {:.4} {:.4}",
        mesh.cell_count(),
        new.cell_count(),
        report.lowest_quality,
        qualities[qualities.len() / 100],
        qualities.iter().sum::<f64>() / qualities.len() as f64,
        report.bad,
        report.unusual
    );
    (new, report)
}

fn check_boundaries(old: &Mesh, new: &Mesh, tolerance: f64) {
    assert_eq!(old.boundary_names(), new.boundary_names());
    assert_eq!(old.domain_names(), new.domain_names());
    for name in old.boundary_names() {
        let [a, b] = [old, new].map(|mesh| mesh.boundary_measure(mesh.boundary(name).unwrap()));
        println!("  {name}: {a} {b}");
        assert!((a - b).abs() <= tolerance * a, "{name}: {a} {b}");
    }
    let [a, b] = [old, new].map(measure);
    println!("  volume: {a} {b}");
    assert!((a - b).abs() <= tolerance * a, "{a} {b}");
}

#[test]
fn boxes_become_finer_and_coarser() {
    let coarse = box_mesh([1.0, 0.6, 0.4], [2, 2, 1]);
    let (fine, report) = remesh(&coarse, |_| Metric::uniform(0.08, 3));
    check_boundaries(&coarse, &fine, 1e-12);
    assert!(report.lowest_quality > 0.2 && report.bad < 0.01);
    let (again, report) = remesh(&fine, |_| Metric::uniform(0.3, 3));
    check_boundaries(&coarse, &again, 1e-12);
    assert!(report.count < 2.0 && report.lowest_quality > 0.2);
}

#[test]
fn cells_follow_layers() {
    let layer = |size: [f64; 3]| {
        Metric([
            size[0].powi(-2),
            size[1].powi(-2),
            size[2].powi(-2),
            0.0,
            0.0,
            0.0,
        ])
    };
    let square = rectangle_mesh([0.0; 2], [1.0; 2], [8, 8]);
    // A thin layer at an angle of 45 degrees.
    let tilted = |p: Point| {
        let across = 0.002 + 0.2 * ((p[0] - p[1]) / 2f64.sqrt()).abs();
        let r = 0.5f64.sqrt();
        Metric::from_eigen([
            (across.min(0.15).powi(-2), [r, -r, 0.0]),
            (0.15f64.powi(-2), [r, r, 0.0]),
            (1.0, [0.0, 0.0, 1.0]),
        ])
    };
    let mut mesh = square.clone();
    let mut report = None;
    // The metric is known better on each mesh.
    for _ in 0..4 {
        let (next, new) = remesh(&mesh, tilted);
        (mesh, report) = (next, Some(new));
    }
    check_boundaries(&square, &mesh, 1e-12);
    let report = report.unwrap();
    assert!(report.lowest_quality > 0.1 && report.unusual < 0.2);

    let cube = box_mesh([1.0; 3], [4, 4, 4]);
    let mut mesh = cube.clone();
    let mut report = None;
    for _ in 0..3 {
        let (next, new) = remesh(&mesh, |p| layer([(0.005 + 0.3 * p[0]).min(0.2), 0.2, 0.2]));
        (mesh, report) = (next, Some(new));
    }
    check_boundaries(&cube, &mesh, 1e-12);
    let report = report.unwrap();
    assert!(report.lowest_quality > 0.05 && report.bad < 0.05);
}

#[test]
fn round_shapes_remain_round() {
    let mut sketch = Sketch::default();
    let outer = sketch.polygon(
        &[[0.0, 0.0], [3.0, 0.0], [3.0, 2.0], [0.0, 2.0]],
        &["bottom", "right", "top", "left"],
    );
    let disc = sketch.circle("interface", [1.0, 1.0], 0.5);
    let hole = sketch.circle("hole", [2.3, 1.0], 0.1);
    sketch.domain("plate", &[&outer, &[disc], &[hole]]);
    sketch.domain("disc", &[&[disc]]);
    let plate = mesh_sketch(&sketch, &MeshOptions::with_size(0.3)).unwrap();
    let (fine, report) = remesh(&plate, |_| Metric::uniform(0.05, 2));
    check_boundaries(&plate, &fine, 1e-3);
    assert!(report.lowest_quality > 0.4);
    let (coarse, report) = remesh(&fine, |_| Metric::uniform(0.5, 2));
    check_boundaries(&plate, &coarse, 2e-3);
    assert!(report.lowest_quality > 0.0);
}

#[test]
fn solids_remain_round() {
    let solid = difference(
        "part",
        &[
            &block("box", [0.0; 3], [2.0, 2.0, 1.0]).unwrap(),
            &cylinder("hole", [1.0, 1.0, -1.0], [0.0, 0.0, 3.0], 0.4).unwrap(),
        ],
    )
    .unwrap();
    let mesh = mesh_solid(&solid, &MeshOptions::with_size(0.4)).unwrap();
    let (fine, report) = remesh(&mesh, |_| Metric::uniform(0.12, 3));
    check_boundaries(&mesh, &fine, 2e-3);
    assert!(report.lowest_quality > 0.15);
    let (coarse, report) = remesh(&fine, |_| Metric::uniform(0.6, 3));
    check_boundaries(&mesh, &coarse, 5e-3);
    assert!(report.lowest_quality > 0.1);
    let ball = mesh_solid(
        &sphere("ball", [0.0; 3], 1.0).unwrap(),
        &MeshOptions::with_size(0.5),
    )
    .unwrap();
    let (fine, report) = remesh(&ball, |p| {
        Metric::uniform(0.06 + 0.3 * norm(sub(p, [1.0, 0.0, 0.0])).min(1.0), 3)
    });
    check_boundaries(&ball, &fine, 2e-3);
    assert!(report.lowest_quality > 0.15);
}
