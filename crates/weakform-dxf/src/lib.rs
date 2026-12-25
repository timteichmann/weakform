//! Import of planar drawings from DXF files.
//!
//! The curves of a drawing need not be connected in any particular order. They are
//! divided where they meet, and the regions between them become the domains of a sketch.
//!
//! The format has no official standard, only the documentation of its vendor.

mod parser;
mod regions;

use weakform_geometry::vector::{Point, distance};
use weakform_geometry::{Curve, Sketch};

use parser::read_curves;
use regions::Arrangement;

#[derive(Clone, Debug, PartialEq)]
pub enum DxfError {
    /// The file does not follow the format.
    Syntax(String),
    /// The curves do not enclose regions as asked for.
    Invalid(String),
}

impl std::fmt::Display for DxfError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            DxfError::Syntax(message) => write!(f, "Invalid DXF file: {message}"),
            DxfError::Invalid(message) => write!(f, "{message}"),
        }
    }
}

impl std::error::Error for DxfError {}

/// A curve in the plane with the name of its layer.
#[derive(Clone, Debug)]
pub(crate) struct Piece {
    pub layer: String,
    pub curve: Curve,
}

/// What to take from a drawing.
#[derive(Clone, Debug, Default)]
pub struct Selection {
    /// The unit of length in meters, unless the file tells it.
    pub unit: Option<f64>,
    /// Only curves on these layers, if there are any.
    pub layers: Vec<String>,
    /// Names of regions with a point inside, in meters. Without any, all regions are
    /// used that are not holes.
    pub domains: Vec<(String, [f64; 2])>,
    /// Names of curves with a point on them. Other curves are named after their layer.
    pub boundaries: Vec<(String, [f64; 2])>,
}

/// Points closer than this are the same, relative to the size of the drawing.
const SAME_POINT: f64 = 1e-5;
/// How far a point that selects a curve may be away from it, relative to the size.
const NEAR_CURVE: f64 = 0.01;

/// A curve of a drawing as a chain of points.
#[derive(Clone, Debug, PartialEq)]
pub struct Chain {
    pub layer: String,
    pub points: Vec<[f64; 2]>,
}

/// Reads all curves of a drawing, whether they enclose regions or not.
pub fn read_chains(data: &[u8], unit: Option<f64>) -> Result<Vec<Chain>, DxfError> {
    let text = String::from_utf8_lossy(data);
    let chain = |piece: Piece| {
        let count = regions::sample_count(&piece.curve);
        let point = |i: usize| {
            let [x, y, _] = piece.curve.point(i as f64 / count as f64);
            [x, y]
        };
        Chain {
            points: (0..=count).map(point).collect(),
            layer: piece.layer,
        }
    };
    let pieces = read_curves(&text, unit)?;
    Ok(pieces.into_iter().map(chain).collect())
}

/// Reads a drawing.
pub fn read_dxf(data: &[u8], selection: &Selection) -> Result<Sketch, DxfError> {
    let text = String::from_utf8_lossy(data);
    let mut pieces = read_curves(&text, selection.unit)?;
    if !selection.layers.is_empty() {
        for layer in &selection.layers {
            if !pieces.iter().any(|piece| piece.layer == *layer) {
                let mut known: Vec<&str> = pieces.iter().map(|p| p.layer.as_str()).collect();
                known.sort_unstable();
                known.dedup();
                let message = format!(
                    "Unknown or empty layer \"{layer}\"; available: {}",
                    known.join(", ")
                );
                return Err(DxfError::Invalid(message));
            }
        }
        pieces.retain(|piece| selection.layers.contains(&piece.layer));
    }
    build(pieces, selection)
}

fn build(pieces: Vec<Piece>, selection: &Selection) -> Result<Sketch, DxfError> {
    let arrangement = Arrangement::new(pieces)?;
    let size = arrangement.size;
    let mut names: Vec<String> = arrangement
        .edges
        .iter()
        .map(|edge| {
            edge.layer
                .replace([' ', '\t', ',', ';', '.', '/', '#', '[', ']', ':'], "_")
        })
        .collect();
    for (name, [x, y]) in &selection.boundaries {
        let point = [*x, *y, 0.0];
        let (nearest, gap) = arrangement.nearest_edge(point);
        if gap > NEAR_CURVE * size {
            let message = format!("No curve at ({x}, {y}) for \"{name}\"");
            return Err(DxfError::Invalid(message));
        }
        names[nearest].clone_from(name);
    }
    let regions = arrangement.regions();
    let mut chosen: Vec<(String, usize)> = Vec::new();
    for (name, [x, y]) in &selection.domains {
        let point = [*x, *y, 0.0];
        let containing = regions.iter().position(|region| region.contains(point));
        let Some(region) = containing else {
            let message = format!("Point ({x}, {y}) of \"{name}\" outside of all closed regions");
            return Err(DxfError::Invalid(message));
        };
        if let Some((other, _)) = chosen.iter().find(|(_, index)| *index == region) {
            let message = format!("Same region for \"{other}\" and \"{name}\"");
            return Err(DxfError::Invalid(message));
        }
        chosen.push((name.clone(), region));
    }
    if selection.domains.is_empty() {
        if !arrangement.open.is_empty() {
            let ends = arrangement.open.iter().take(4);
            let ends: Vec<String> = ends.map(|[x, y, _]| format!("({x:.6}, {y:.6})")).collect();
            let message = format!(
                "Open outline at {}; closed outline, layer selection or named domains required",
                ends.join(", ")
            );
            return Err(DxfError::Invalid(message));
        }
        let solid = (0..regions.len()).filter(|&i| !regions[i].is_hole);
        chosen = solid
            .enumerate()
            .map(|(index, region)| (format!("domain_{}", index + 1), region))
            .collect();
    }

    let mut sketch = Sketch::default();
    let used: Vec<usize> = {
        let loops = chosen
            .iter()
            .flat_map(|(_, region)| &regions[*region].loops);
        let mut used: Vec<usize> = loops.flatten().copied().collect();
        used.sort_unstable();
        used.dedup();
        used
    };
    let mut points = vec![None; arrangement.vertices.len()];
    let mut indices = vec![usize::MAX; arrangement.edges.len()];
    for &index in &used {
        let edge = &arrangement.edges[index];
        let ends = edge.vertices.map(|v| {
            let [x, y, _] = arrangement.vertices[v];
            *points[v].get_or_insert_with(|| sketch.point(x, y))
        });
        indices[index] = sketch.curve(&names[index], edge.curve.clone(), ends);
    }
    for (name, region) in &chosen {
        let loops: Vec<Vec<usize>> = regions[*region]
            .loops
            .iter()
            .map(|edges| edges.iter().map(|&edge| indices[edge]).collect())
            .collect();
        let loops: Vec<&[usize]> = loops.iter().map(Vec::as_slice).collect();
        sketch.domain(name, &loops);
    }
    Ok(sketch)
}

/// The distance of a point from a polygon through points of a curve.
pub(crate) fn distance_to_curve(curve: &Curve, point: Point) -> (f64, f64) {
    let count = regions::sample_count(curve);
    let mut best = (0.0, f64::INFINITY);
    for i in 0..=count {
        let t = i as f64 / count as f64;
        let gap = distance(curve.point(t), point);
        if gap < best.1 {
            best = (t, gap);
        }
    }
    // The distance has one minimum between the neighbors of the best sample.
    let step = 1.0 / count as f64;
    let (mut low, mut high) = ((best.0 - step).max(0.0), (best.0 + step).min(1.0));
    for _ in 0..60 {
        let [a, b] = [0.382, 0.618].map(|f| low + f * (high - low));
        if distance(curve.point(a), point) < distance(curve.point(b), point) {
            high = b;
        } else {
            low = a;
        }
    }
    let t = (low + high) / 2.0;
    let gap = distance(curve.point(t), point);
    if gap < best.1 { (t, gap) } else { best }
}

#[cfg(test)]
mod tests {
    use weakform_mesh::{Mesh, MeshOptions, mesh_sketch};

    use super::*;

    /// A file with the given entities.
    fn file(entities: &str) -> String {
        format!(
            "0\nSECTION\n2\nHEADER\n9\n$INSUNITS\n70\n4\n0\nENDSEC\n0\nSECTION\n2\nENTITIES\n{entities}0\nENDSEC\n0\nEOF\n"
        )
    }

    fn line(layer: &str, [a, b, c, d]: [f64; 4]) -> String {
        format!("0\nLINE\n8\n{layer}\n10\n{a}\n20\n{b}\n11\n{c}\n21\n{d}\n")
    }

    fn circle(layer: &str, [x, y, r]: [f64; 3]) -> String {
        format!("0\nCIRCLE\n8\n{layer}\n10\n{x}\n20\n{y}\n40\n{r}\n")
    }

    fn mesh(text: &str, selection: &Selection) -> Mesh {
        let sketch = read_dxf(text.as_bytes(), selection).unwrap();
        mesh_sketch(&sketch, &MeshOptions::with_size(0.005)).unwrap()
    }

    fn area(mesh: &Mesh, domain: &str) -> f64 {
        let id = mesh.domain(domain).unwrap();
        let cells = (0..mesh.cell_count()).filter(|&cell| mesh.cell_domain(cell) == id);
        cells.map(|cell| mesh.cell_measure(cell)).sum()
    }

    #[test]
    fn regions_follow_from_loose_curves() {
        // A plate of 100 mm x 50 mm with a hole, drawn in any order and direction. The
        // divider touches both sides.
        let text = file(
            &[
                line("top", [100.0, 50.0, 0.0, 50.0]),
                line("bottom", [0.0, 0.0, 100.0, 0.0]),
                line("side", [0.0, 50.0, 0.0, 0.0]),
                line("side", [100.0, 0.0, 100.0, 50.0]),
                line("divider", [50.0, 0.0, 50.0, 50.0]),
                circle("hole", [25.0, 25.0, 10.0]),
            ]
            .concat(),
        );
        let plate = mesh(&text, &Selection::default());
        assert_eq!(plate.domain_names().len(), 2);
        let hole = std::f64::consts::PI * 1e-4;
        let sum = area(&plate, "domain_1") + area(&plate, "domain_2");
        // The mesh follows the circle by straight sides.
        assert!((sum - (5e-3 - hole)).abs() < 1e-7, "{sum}");
        let bottom = plate.boundary_measure(plate.boundary("bottom").unwrap());
        assert!((bottom - 0.1).abs() < 1e-12);

        // Names for regions and curves, and the hole as a part of its own.
        let selection = Selection {
            domains: vec![
                ("left".to_owned(), [0.01, 0.01]),
                ("pin".to_owned(), [0.025, 0.025]),
            ],
            boundaries: vec![("foot".to_owned(), [0.02, 0.0])],
            ..Selection::default()
        };
        let parts = mesh(&text, &selection);
        assert!((area(&parts, "left") - (2.5e-3 - hole)).abs() < 1e-7);
        assert!((area(&parts, "pin") - hole).abs() < 1e-7);
        let foot = parts.boundary_measure(parts.boundary("foot").unwrap());
        assert!((foot - 0.05).abs() < 1e-12);
    }

    #[test]
    fn curves_are_divided_where_they_cross() {
        // Two circles whose overlap is a region of its own.
        let text = file(
            &[
                circle("a", [0.0, 0.0, 30.0]),
                circle("b", [30.0, 0.0, 30.0]),
            ]
            .concat(),
        );
        let lens = Selection {
            domains: vec![("lens".to_owned(), [0.015, 0.0])],
            ..Selection::default()
        };
        let result = mesh(&text, &lens);
        let expected = 9e-4 * (2.0 * std::f64::consts::PI / 3.0 - 3f64.sqrt() / 2.0);
        assert!((area(&result, "lens") - expected).abs() < 1e-8);
    }

    #[test]
    fn polylines_blocks_and_ellipses_are_read() {
        // A slot from a polyline with round ends, 40 mm between its centers, used twice.
        let slot = "0\nLWPOLYLINE\n8\nslot\n90\n4\n70\n1\n10\n0\n20\n0\n10\n40\n20\n0\n42\n1\n\
                    10\n40\n20\n10\n10\n0\n20\n10\n42\n1\n";
        let insert = "0\nINSERT\n8\n0\n2\npart\n10\n0\n20\n30\n0\nINSERT\n8\n0\n2\npart\n10\n\
                      100\n20\n30\n50\n90\n";
        let ellipse = "0\nELLIPSE\n8\nrim\n10\n50\n20\n-50\n11\n30\n21\n0\n40\n0.5\n41\n0\n42\n\
                       6.283185307179586\n";
        let text = format!(
            "0\nSECTION\n2\nBLOCKS\n0\nBLOCK\n8\n0\n2\npart\n10\n0\n20\n0\n{slot}0\nENDBLK\n0\n\
             ENDSEC\n{}",
            file(&format!("{insert}{ellipse}"))
        );
        let result = mesh(&text, &Selection::default());
        let pi = std::f64::consts::PI;
        assert!((area(&result, "domain_1") - pi * 0.03 * 0.015).abs() < 1e-7);
        for name in ["domain_2", "domain_3"] {
            assert!((area(&result, name) - (4e-4 + pi * 25e-6)).abs() < 1e-8);
        }
    }

    #[test]
    fn blocks_repeat_in_rows_and_columns() {
        // Three columns and two rows of a disk with 5 mm radius, turned by 90 degrees.
        let insert =
            "0\nINSERT\n8\n0\n2\npart\n10\n0\n20\n0\n50\n90\n70\n3\n71\n2\n44\n20\n45\n40\n";
        let text = format!(
            "0\nSECTION\n2\nBLOCKS\n0\nBLOCK\n8\n0\n2\npart\n10\n0\n20\n0\n{}0\nENDBLK\n0\nENDSEC\n{}",
            circle("0", [0.0, 0.0, 5.0]),
            file(insert)
        );
        let chains = read_chains(text.as_bytes(), None).unwrap();
        assert_eq!(chains.len(), 6);
        // The columns follow the y axis and the rows the negative x axis.
        let [x, y] = chains[5].points[0];
        assert!(distance([x, y, 0.0], [-0.04, 0.045, 0.0]) < 1e-12);
    }

    #[test]
    fn control_points_of_smoothed_polylines_are_left_out() {
        let vertex = |[x, y]: [f64; 2], flag: usize| {
            format!("0\nVERTEX\n8\n0\n10\n{x}\n20\n{y}\n70\n{flag}\n")
        };
        let text = [
            "0\nPOLYLINE\n8\n0\n66\n1\n70\n4\n".to_owned(),
            vertex([0.0, 0.0], 8),
            vertex([10.0, 30.0], 16),
            vertex([20.0, 0.0], 8),
            "0\nSEQEND\n8\n0\n".to_owned(),
        ];
        let chains = read_chains(file(&text.concat()).as_bytes(), None).unwrap();
        assert_eq!(chains.len(), 1);
        assert_eq!(chains[0].points, [[0.0, 0.0], [0.02, 0.0]]);
    }

    #[test]
    fn neighbors_may_touch_and_share_parts_of_lines() {
        // Two rectangles of different height, drawn separately, and a disk of 10 mm that
        // touches the top of the first one and a line.
        let rectangle = |[a, b, c, d]: [f64; 4]| {
            [[a, b, c, b], [c, b, c, d], [c, d, a, d], [a, d, a, b]].map(|side| line("0", side))
        };
        let text = [
            rectangle([0.0, 0.0, 40.0, 20.0]).concat(),
            rectangle([40.0, 5.0, 70.0, 45.0]).concat(),
            circle("disk", [30.0, 30.0, 10.0]),
        ]
        .concat();
        let result = mesh(&file(&text), &Selection::default());
        let areas = [1.2e-3, 8e-4, std::f64::consts::PI * 1e-4];
        for (index, expected) in areas.into_iter().enumerate() {
            let value = area(&result, &format!("domain_{}", index + 1));
            assert!((value / expected - 1.0).abs() < 1e-3, "{value} {expected}");
        }
        // The gap between the three is enclosed as well.
        assert_eq!(result.domain_names().len(), 4);
    }

    #[test]
    fn splines_are_read() {
        // A half circle as a rational spline, closed by a line.
        let mut text = "0\nSPLINE\n8\nround\n70\n12\n71\n2\n72\n8\n73\n5\n".to_owned();
        for knot in [0, 0, 0, 1, 1, 2, 2, 2] {
            text += &format!("40\n{knot}\n");
        }
        for weight in [1.0, 0.5f64.sqrt(), 1.0, 0.5f64.sqrt(), 1.0] {
            text += &format!("41\n{weight}\n");
        }
        for [x, y] in [[50, 0], [50, 50], [0, 50], [-50, 50], [-50, 0]] {
            text += &format!("10\n{x}\n20\n{y}\n30\n0\n");
        }
        text += &line("base", [50.0, 0.0, -50.0, 0.0]);
        let result = mesh(&file(&text), &Selection::default());
        let expected = std::f64::consts::PI * 0.05 * 0.05 / 2.0;
        assert!((area(&result, "domain_1") / expected - 1.0).abs() < 1e-3);
        let round = result.boundary_measure(result.boundary("round").unwrap());
        assert!((round / (std::f64::consts::PI * 0.05) - 1.0).abs() < 1e-3);
    }

    #[test]
    fn open_outlines_are_reported() {
        let text = file(
            &[
                line("0", [0.0, 0.0, 10.0, 0.0]),
                line("0", [10.0, 0.0, 10.0, 10.0]),
                line("0", [10.0, 10.0, 0.0, 9.0]),
            ]
            .concat(),
        );
        let error = read_dxf(text.as_bytes(), &Selection::default()).unwrap_err();
        let DxfError::Invalid(message) = error else {
            panic!("the file is correct");
        };
        assert!(message.contains("0.009"), "{message}");
        // The curves can still be shown.
        let chains = read_chains(text.as_bytes(), None).unwrap();
        assert_eq!(chains.len(), 3);
        let ends = [[0.01, 0.01], [0.0, 0.009]];
        for (point, end) in chains[2].points.iter().zip(ends) {
            assert!((point[0] - end[0]).abs() < 1e-12 && (point[1] - end[1]).abs() < 1e-12);
        }
        assert!(read_dxf(b"solid cube", &Selection::default()).is_err());
    }
}
