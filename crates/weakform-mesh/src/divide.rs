//! Division of polygons and polyhedra into triangles and tetrahedra.
//!
//! Each convex shape is divided from the first of its corners in an order of all points, so
//! that shapes on both sides of a face agree on its triangles and no points are added. Shapes for
//! which this does not work get a point in the middle.
//!
//! The order has nothing to do with that of the points. In regular meshes, all diagonals would
//! have the same direction otherwise, which shocks along the cells turn into errors of
//! several percent behind them.

use weakform_geometry::vector::{Point, add, cross, dot, norm, scale, sub};

use crate::quality;

/// A triangle in a face with less than this part of its area counts as degenerate.
const FLAT: f64 = 1e-6;
/// How much better the worst part has to be with an additional point.
const WORTH_A_POINT: f64 = 4.0;

/// Divisions count as equal if their worst parts differ by less.
const SIMILAR: f64 = 0.2;

/// Cells with any number of flat faces.
pub struct Polyhedral {
    pub points: Vec<Point>,
    /// The corners of each face in their order around it.
    pub faces: Vec<Vec<usize>>,
    /// The cells that each face belongs to. Seen from outside of the first one, its corners
    /// have a counterclockwise order.
    pub sides: Vec<(usize, Option<usize>)>,
    pub cell_count: usize,
}

/// What polyhedra are divided into.
pub struct Divided {
    /// Those that were given, followed by others.
    pub points: Vec<Point>,
    pub cells: Vec<[usize; 4]>,
    /// The polyhedron that each cell is a part of.
    pub origins: Vec<usize>,
    /// The triangles of each face.
    pub triangles: Vec<Vec<[usize; 3]>>,
}

/// A cell that cannot be divided, as it is not convex enough.
#[derive(Clone, Debug, PartialEq)]
pub struct Indivisible {
    pub cell: usize,
    pub place: Point,
}

/// The place of a point in an order without any pattern.
fn rank(point: usize) -> u64 {
    let mut value = (point as u64 + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    value = (value ^ (value >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    value = (value ^ (value >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    value ^ (value >> 31)
}

fn middle(points: impl Iterator<Item = Point>) -> Point {
    let (sum, count) = points.fold(([0.0; 3], 0), |(sum, count), point| {
        (add(sum, point), count + 1)
    });
    scale(sum, 1.0 / f64::from(count.max(1)))
}

/// Twice the area of a triangle as a vector.
fn normal([a, b, c]: [Point; 3]) -> Point {
    cross(sub(b, a), sub(c, a))
}

/// The triangles between a corner of a polygon and all sides that do not touch it.
fn fan(corners: &[usize], first: usize) -> impl Iterator<Item = [usize; 3]> + Clone {
    let corner = move |i: usize| corners[(first + i) % corners.len()];
    (1..corners.len() - 1).map(move |i| [corner(0), corner(i), corner(i + 1)])
}

/// The triangles between a point and all sides of a polygon.
fn around(corners: &[usize], point: usize) -> impl Iterator<Item = [usize; 3]> {
    let next = corners.iter().cycle().skip(1);
    corners.iter().zip(next).map(move |(&a, &b)| [point, a, b])
}

/// The smallest part that a triangle has in the area of all, or less than zero if one is
/// turned around.
fn least_share(points: &[Point], triangles: impl Iterator<Item = [usize; 3]> + Clone) -> f64 {
    let normal = |corners: [usize; 3]| normal(corners.map(|v| points[v]));
    let total = triangles.clone().map(normal).fold([0.0; 3], add);
    let size = dot(total, total);
    let shares = triangles.map(|corners| dot(normal(corners), total) / size);
    shares.fold(f64::INFINITY, f64::min)
}

/// Divides a polygon in space, which may add its middle to the points.
fn divide_face(points: &mut Vec<Point>, corners: &[usize]) -> Vec<[usize; 3]> {
    let first = (0..corners.len()).min_by_key(|&i| rank(corners[i]));
    let first = first.unwrap_or(0);
    if least_share(points, fan(corners, first)) > FLAT {
        return fan(corners, first).collect();
    }
    points.push(middle(corners.iter().map(|&v| points[v])));
    around(corners, points.len() - 1).collect()
}

/// Divides planar polygons with a counterclockwise order of corners. Returns the triangles and
/// the polygon of each.
///
/// # Panics
/// If a polygon has less than three corners.
pub fn divide_polygons(
    points: &mut Vec<Point>,
    polygons: &[Vec<usize>],
) -> Result<(Vec<[usize; 3]>, Vec<usize>), Indivisible> {
    let (mut cells, mut origins) = (Vec::new(), Vec::new());
    for (cell, corners) in polygons.iter().enumerate() {
        assert!(corners.len() > 2, "polygons have three corners or more");
        // Only sides are shared, so that any good division is possible.
        let best = |triangles: &[[usize; 3]], points: &[Point]| {
            let quality = |triangle: &[usize; 3]| {
                let corners = triangle.map(|v| points[v]);
                let [a, b, c] = corners;
                let sides = [sub(b, a), sub(c, b), sub(a, c)].map(|side| dot(side, side));
                normal(corners)[2] / sides.iter().sum::<f64>()
            };
            triangles.iter().map(quality).fold(f64::INFINITY, f64::min)
        };
        let fans = (0..corners.len()).map(|first| fan(corners, first).collect::<Vec<_>>());
        let mut fans: Vec<_> = fans.map(|fan| (best(&fan, points), fan)).collect();
        let largest = fans
            .iter()
            .map(|fan| fan.0)
            .fold(f64::NEG_INFINITY, f64::max);
        fans.retain(|fan| fan.0 >= largest - SIMILAR * largest.abs());
        let fans = fans.into_iter();
        let first = fans.min_by_key(|(_, fan)| rank(fan[0][0]));
        let (worst, fan) = first.expect("one is the best");
        points.push(middle(corners.iter().map(|&v| points[v])));
        let with_middle: Vec<[usize; 3]> = around(corners, points.len() - 1).collect();
        let other = best(&with_middle, points);
        let chosen = if other > WORTH_A_POINT * worst.max(0.0) {
            with_middle
        } else {
            points.pop();
            fan
        };
        if worst.max(other) <= 0.0 {
            let place = middle(corners.iter().map(|&v| points[v]));
            return Err(Indivisible { cell, place });
        }
        origins.extend(std::iter::repeat_n(cell, chosen.len()));
        cells.extend(chosen);
    }
    Ok((cells, origins))
}

impl Polyhedral {
    /// Divides all cells into tetrahedra that fit together.
    ///
    /// # Panics
    /// If a face has less than three corners, or a number is too large.
    pub fn divide(self) -> Result<Divided, Indivisible> {
        let mut points = self.points;
        let mut faces_of: Vec<Vec<(usize, bool)>> = vec![Vec::new(); self.cell_count];
        for (face, &(first, second)) in self.sides.iter().enumerate() {
            faces_of[first].push((face, false));
            if let Some(second) = second {
                faces_of[second].push((face, true));
            }
        }
        let triangles: Vec<Vec<[usize; 3]>> = self
            .faces
            .iter()
            .map(|corners| {
                assert!(corners.len() > 2, "faces have three corners or more");
                divide_face(&mut points, corners)
            })
            .collect();
        let (mut cells, mut origins) = (Vec::new(), Vec::new());
        for (cell, faces) in faces_of.iter().enumerate() {
            let outer = faces.iter().flat_map(|&(face, is_reversed)| {
                triangles[face].iter().map(move |&[a, b, c]| {
                    // The order that belongs to the inside
                    if is_reversed { [a, b, c] } else { [a, c, b] }
                })
            });
            let outer: Vec<[usize; 3]> = outer.collect();
            let corners = || faces.iter().flat_map(|&(face, _)| self.faces[face].iter());
            let parts = |apex: usize| {
                let others = outer.iter().filter(move |corners| !corners.contains(&apex));
                others.map(move |&[a, b, c]| [a, b, c, apex])
            };
            let worst = |points: &[Point], apex: usize| {
                let qualities = parts(apex).map(|part| quality(part.map(|v| points[v])));
                qualities.fold(f64::INFINITY, f64::min)
            };
            let first = corners().min_by_key(|&&corner| rank(corner));
            let first = first.copied().unwrap_or(0);
            let (mut apex, mut best) = (first, worst(&points, first));
            // Those of faces with many corners would move the first one to the side.
            let areas = outer.iter().map(|corners| {
                let corners = corners.map(|v| points[v]);
                let area = norm(normal(corners));
                (area, scale(middle(corners.into_iter()), area))
            });
            let (area, sum) = areas.fold((0.0, [0.0; 3]), |(area, sum), part| {
                (area + part.0, add(sum, part.1))
            });
            let middles = [
                scale(sum, 1.0 / area),
                middle(corners().map(|&corner| points[corner])),
            ];
            for place in middles {
                points.push(place);
                let other = worst(&points, points.len() - 1);
                if other > WORTH_A_POINT * best.max(0.0) {
                    (apex, best) = (points.len() - 1, other);
                    break;
                }
                points.pop();
            }
            if best.is_nan() || best <= 0.0 {
                let place = middles[1];
                return Err(Indivisible { cell, place });
            }
            let start = cells.len();
            cells.extend(parts(apex));
            origins.extend(std::iter::repeat_n(cell, cells.len() - start));
        }
        Ok(Divided {
            points,
            cells,
            origins,
            triangles,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::signed_volume;

    /// The corners of a box and its faces, seen from outside.
    fn cuboid([low, high]: [Point; 2]) -> (Vec<Point>, Vec<Vec<usize>>) {
        let ends = [low, high];
        let corner = |i: usize| [ends[i & 1][0], ends[i >> 1 & 1][1], ends[i >> 2][2]];
        let faces = [
            [0, 4, 6, 2],
            [1, 3, 7, 5],
            [0, 1, 5, 4],
            [2, 6, 7, 3],
            [0, 2, 3, 1],
            [4, 5, 7, 6],
        ];
        (
            (0..8).map(corner).collect(),
            faces.map(|face| face.to_vec()).to_vec(),
        )
    }

    fn volume(divided: &Divided) -> f64 {
        let cells = divided.cells.iter();
        cells
            .map(|cell| signed_volume(cell.map(|v| divided.points[v])))
            .sum()
    }

    #[test]
    fn boxes_need_no_further_points() {
        let (points, faces) = cuboid([[0.0; 3], [2.0, 1.0, 1.0]]);
        let sides = vec![(0, None); 6];
        let mesh = Polyhedral {
            points,
            faces,
            sides,
            cell_count: 1,
        };
        let divided = mesh.divide().unwrap();
        assert_eq!((divided.points.len(), divided.cells.len()), (8, 6));
        assert!((volume(&divided) - 2.0).abs() < 1e-14);
    }

    #[test]
    fn faces_may_lie_in_the_same_plane() {
        // The upper side of a box consists of two rectangles, whose common line ends in the
        // middle of two edges.
        let (mut points, mut faces) = cuboid([[0.0; 3], [1.0; 3]]);
        points.extend([[0.5, 0.0, 1.0], [0.5, 1.0, 1.0]]);
        faces[2] = vec![0, 1, 5, 8, 4];
        faces[3] = vec![2, 6, 9, 7, 3];
        faces[5] = vec![4, 8, 9, 6];
        faces.push(vec![8, 5, 7, 9]);
        let mesh = Polyhedral {
            points,
            faces,
            sides: vec![(0, None); 7],
            cell_count: 1,
        };
        let divided = mesh.divide().unwrap();
        assert!((volume(&divided) - 1.0).abs() < 1e-14);
        let is_whole = |cell: &[usize; 4]| signed_volume(cell.map(|v| divided.points[v])) > 1e-3;
        assert!(divided.cells.iter().all(is_whole));
    }

    #[test]
    fn polygons_are_divided_well() {
        let corner = |i: usize| {
            let angle = std::f64::consts::TAU * i as f64 / 6.0;
            [angle.cos(), angle.sin(), 0.0]
        };
        let mut points: Vec<Point> = (0..6).map(corner).collect();
        let (cells, origins) = divide_polygons(&mut points, &[(0..6).collect()]).unwrap();
        assert_eq!(cells.len(), origins.len());
        let areas = cells
            .iter()
            .map(|cell| normal(cell.map(|v| points[v]))[2] / 2.0);
        assert!((areas.sum::<f64>() - 1.5 * 3.0_f64.sqrt()).abs() < 1e-14);
        let turned = divide_polygons(&mut points, &[vec![2, 1, 0]]);
        assert_eq!(turned.unwrap_err().cell, 0);
    }
}
