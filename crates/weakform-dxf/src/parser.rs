use std::collections::HashMap;
use std::f64::consts::TAU;
use std::sync::Arc;

use weakform_geometry::vector::{Point, add, distance, scale, sub};
use weakform_geometry::{Curve, SplineCurve};

use crate::{DxfError, Piece};

/// Blocks may contain other blocks, but not themselves.
const DEEPEST_BLOCK: usize = 16;

/// Largest number of columns or rows of a repeated block. The format stores it in 16 bits.
const MOST_COPIES: f64 = 32767.0;

/// An entity: its type and pairs of a group code and a value.
struct Entity<'a> {
    kind: &'a str,
    groups: Vec<(i32, &'a str)>,
}

impl<'a> Entity<'a> {
    fn text(&self, code: i32) -> Option<&'a str> {
        let group = self.groups.iter().find(|(other, _)| *other == code);
        group.map(|(_, value)| *value)
    }

    fn numbers(&self, code: i32) -> Result<Vec<f64>, DxfError> {
        let groups = self.groups.iter().filter(|(other, _)| *other == code);
        groups.map(|(_, value)| number(value)).collect()
    }

    fn number(&self, code: i32, default: f64) -> Result<f64, DxfError> {
        self.text(code).map_or(Ok(default), number)
    }

    /// How often something is repeated, which is once unless the entity tells.
    fn count(&self, code: i32) -> Result<usize, DxfError> {
        match self.number(code, 1.0)? {
            // Programs treat zero as a missing value.
            value if value < 1.0 => Ok(1),
            value if value <= MOST_COPIES => Ok(value as usize),
            value => Err(DxfError::Syntax(format!("too many copies: {value}"))),
        }
    }

    fn point(&self, code: i32) -> Result<Point, DxfError> {
        Ok([self.number(code, 0.0)?, self.number(code + 10, 0.0)?, 0.0])
    }

    fn layer(&self) -> &'a str {
        self.text(8).unwrap_or("0")
    }

    /// Whether the entity is drawn on the back of the plane.
    fn is_mirrored(&self) -> Result<bool, DxfError> {
        Ok(self.number(230, 1.0)? < 0.0)
    }
}

fn number(text: &str) -> Result<f64, DxfError> {
    let value = text.parse::<f64>().ok().filter(|value| value.is_finite());
    value.ok_or_else(|| DxfError::Syntax(format!("number expected instead of \"{text}\"")))
}

/// A movement in the plane: `x`, `y` and the offset.
#[derive(Clone, Copy)]
struct Placement {
    x: Point,
    y: Point,
    offset: Point,
}

impl Placement {
    const SAME: Placement = Placement {
        x: [1.0, 0.0, 0.0],
        y: [0.0, 1.0, 0.0],
        offset: [0.0; 3],
    };

    fn turned(&self, p: Point) -> Point {
        add(scale(self.x, p[0]), scale(self.y, p[1]))
    }

    fn moved(&self, p: Point) -> Point {
        add(self.turned(p), self.offset)
    }

    fn after(&self, first: &Placement) -> Placement {
        Placement {
            x: self.turned(first.x),
            y: self.turned(first.y),
            offset: self.moved(first.offset),
        }
    }
}

/// Reads all curves and converts them to meters. The file may tell the unit as well.
pub(crate) fn read_curves(text: &str, unit: Option<f64>) -> Result<Vec<Piece>, DxfError> {
    if text.starts_with("AutoCAD Binary DXF") {
        let message = "binary format not supported, ASCII format required";
        return Err(DxfError::Syntax(message.to_owned()));
    }
    let mut groups = Vec::new();
    let mut lines = text.lines().map(str::trim);
    while let Some(code) = lines.next() {
        let Ok(code) = code.parse::<i32>() else {
            if code.is_empty() {
                continue;
            }
            return Err(DxfError::Syntax(format!(
                "invalid group code \"{code:.40}\""
            )));
        };
        let Some(value) = lines.next() else {
            break;
        };
        groups.push((code, value));
    }
    let given = unit;
    let unit = groups.iter().position(|group| *group == (9, "$INSUNITS"));
    let unit = unit.and_then(|index| groups.get(index + 1));
    let unit = unit.and_then(|(_, value)| match *value {
        "1" => Some(0.0254),
        "2" => Some(0.3048),
        "4" => Some(1e-3),
        "5" => Some(0.01),
        "6" => Some(1.0),
        "8" => Some(0.0254e-6),
        "9" => Some(0.0254e-3),
        "10" => Some(0.9144),
        "12" => Some(1e-9),
        "13" => Some(1e-6),
        "14" => Some(0.1),
        _ => None,
    });
    let unit = given.or(unit);

    let mut section = "";
    let mut entities: Vec<Entity> = Vec::new();
    let mut blocks: HashMap<&str, (Point, Vec<Entity>)> = HashMap::new();
    let mut block: Option<(&str, Point, Vec<Entity>)> = None;
    let mut index = 0;
    while index < groups.len() {
        let (code, kind) = groups[index];
        index += 1;
        if code != 0 {
            continue;
        }
        let length = groups[index..]
            .iter()
            .take_while(|(code, _)| *code != 0)
            .count();
        let entity = Entity {
            kind,
            groups: groups[index..index + length].to_vec(),
        };
        index += length;
        match (kind, section) {
            ("SECTION", _) => section = entity.text(2).unwrap_or(""),
            ("ENDSEC", _) => section = "",
            ("BLOCK", "BLOCKS") => {
                block = Some((entity.text(2).unwrap_or(""), entity.point(10)?, Vec::new()));
            }
            ("ENDBLK", "BLOCKS") => {
                if let Some((name, base, content)) = block.take() {
                    blocks.insert(name, (base, content));
                }
            }
            (_, "BLOCKS") => {
                if let Some((_, _, content)) = &mut block {
                    content.push(entity);
                }
            }
            (_, "ENTITIES") => entities.push(entity),
            _ => {}
        }
    }
    let mut pieces = Vec::new();
    let to_meters = Placement {
        x: [unit.unwrap_or(1.0), 0.0, 0.0],
        y: [0.0, unit.unwrap_or(1.0), 0.0],
        offset: [0.0; 3],
    };
    convert(&entities, &blocks, &to_meters, None, 0, &mut pieces)?;
    if pieces.is_empty() {
        return Err(DxfError::Syntax("no curves".to_owned()));
    }
    if unit.is_none() {
        let message = "Length unit not defined in drawing; \"unit\" required";
        return Err(DxfError::Invalid(message.to_owned()));
    }
    Ok(pieces)
}

/// Converts entities. Those on layer 0 of a block take the layer of its insertion.
fn convert(
    entities: &[Entity<'_>],
    blocks: &HashMap<&str, (Point, Vec<Entity<'_>>)>,
    placement: &Placement,
    layer: Option<&str>,
    depth: usize,
    pieces: &mut Vec<Piece>,
) -> Result<(), DxfError> {
    let mut entities = entities.iter();
    while let Some(entity) = entities.next() {
        let own = match (entity.layer(), layer) {
            ("0", Some(layer)) => layer,
            (own, _) => own,
        };
        let mirror = if entity.is_mirrored()? {
            Placement {
                x: [-1.0, 0.0, 0.0],
                ..Placement::SAME
            }
        } else {
            Placement::SAME
        };
        let local = placement.after(&mirror);
        let mut push = |curve: Curve| {
            pieces.push(Piece {
                layer: own.to_owned(),
                curve,
            });
        };
        match entity.kind {
            // Lines, ellipses and splines are given in space, not on their plane.
            "LINE" => {
                let [start, end] =
                    [entity.point(10)?, entity.point(11)?].map(|p| placement.moved(p));
                push(Curve::Line { start, end });
            }
            "CIRCLE" | "ARC" => {
                let radius = entity.number(40, 0.0)?;
                let [start, end] = match entity.kind {
                    "ARC" => [entity.number(50, 0.0)?, entity.number(51, 360.0)?],
                    _ => [0.0, 360.0],
                };
                let sweep = (end - start).rem_euclid(360.0);
                let sweep = if sweep == 0.0 { 360.0 } else { sweep };
                push(Curve::Arc {
                    center: local.moved(entity.point(10)?),
                    x: scale(local.x, radius),
                    y: scale(local.y, radius),
                    start_angle: start.to_radians(),
                    sweep: sweep.to_radians(),
                });
            }
            "ELLIPSE" => {
                let major = entity.point(11)?;
                let ratio = entity.number(40, 1.0)?;
                let side = if entity.is_mirrored()? { -ratio } else { ratio };
                let minor = [-major[1] * side, major[0] * side, 0.0];
                let start = entity.number(41, 0.0)?;
                let sweep = (entity.number(42, TAU)? - start).rem_euclid(TAU);
                let is_full = !(1e-9..=TAU - 1e-9).contains(&sweep);
                push(Curve::Arc {
                    center: placement.moved(entity.point(10)?),
                    x: placement.turned(major),
                    y: placement.turned(minor),
                    start_angle: start,
                    sweep: if is_full { TAU } else { sweep },
                });
            }
            "LWPOLYLINE" => {
                let mut points: Vec<(Point, f64)> = Vec::new();
                for &(code, value) in &entity.groups {
                    match code {
                        10 => points.push(([number(value)?, 0.0, 0.0], 0.0)),
                        20 | 42 => {
                            if let Some(last) = points.last_mut() {
                                let target = if code == 20 {
                                    &mut last.0[1]
                                } else {
                                    &mut last.1
                                };
                                *target = number(value)?;
                            }
                        }
                        _ => {}
                    }
                }
                let is_closed = entity.number(70, 0.0)? as i64 & 1 == 1;
                polyline(&points, is_closed, &local, &mut push);
            }
            "POLYLINE" => {
                let is_closed = entity.number(70, 0.0)? as i64 & 1 == 1;
                let mut points = Vec::new();
                let mut controls = Vec::new();
                for vertex in entities.by_ref() {
                    if vertex.kind != "VERTEX" {
                        break;
                    }
                    let point = (vertex.point(10)?, vertex.number(42, 0.0)?);
                    // A smoothed polyline comes with the control points of its curve.
                    if vertex.number(70, 0.0)? as i64 & 16 == 0 {
                        points.push(point);
                    } else {
                        controls.push(point);
                    }
                }
                let points = if points.is_empty() { controls } else { points };
                polyline(&points, is_closed, &local, &mut push);
            }
            "SPLINE" => push(spline(entity, placement)?),
            "INSERT" => {
                let name = entity.text(2).unwrap_or("");
                let Some((base, content)) = blocks.get(name) else {
                    let message = format!("block \"{name}\" missing");
                    return Err(DxfError::Syntax(message));
                };
                if depth == DEEPEST_BLOCK {
                    let message = format!("circular reference in block \"{name}\"");
                    return Err(DxfError::Syntax(message));
                }
                let (sin, cos) = entity.number(50, 0.0)?.to_radians().sin_cos();
                let [sx, sy] = [entity.number(41, 1.0)?, entity.number(42, 1.0)?];
                let turn = Placement {
                    x: [cos * sx, sin * sx, 0.0],
                    y: [-sin * sy, cos * sy, 0.0],
                    offset: [0.0; 3],
                };
                let offset = sub(entity.point(10)?, turn.turned(*base));
                // Blocks may be repeated in columns and rows, which turn with them.
                let [columns, rows] = [entity.count(70)?, entity.count(71)?];
                let [across, up] = [entity.number(44, 0.0)?, entity.number(45, 0.0)?];
                for (row, column) in (0..rows).flat_map(|r| (0..columns).map(move |c| (r, c))) {
                    let [x, y] = [column as f64 * across, row as f64 * up];
                    let step = [cos * x - sin * y, sin * x + cos * y, 0.0];
                    let offset = add(offset, step);
                    let place = local.after(&Placement { offset, ..turn });
                    convert(content, blocks, &place, Some(own), depth + 1, pieces)?;
                }
            }
            // Texts, dimensions, hatches and the like do not belong to the shape.
            _ => {}
        }
    }
    Ok(())
}

/// Adds the sides between points, each with a bulge: the tangent of a quarter of the
/// angle of its arc.
fn polyline(
    points: &[(Point, f64)],
    is_closed: bool,
    placement: &Placement,
    push: &mut impl FnMut(Curve),
) {
    let count = points.len();
    let sides = if is_closed {
        count
    } else {
        count.saturating_sub(1)
    };
    for i in 0..sides {
        let (a, bulge) = points[i];
        let (b, _) = points[(i + 1) % count];
        if distance(a, b) == 0.0 {
            continue;
        }
        if bulge == 0.0 {
            let [start, end] = [a, b].map(|p| placement.moved(p));
            push(Curve::Line { start, end });
            continue;
        }
        // The center is on the left for angles below half a turn counterclockwise.
        let angle = 4.0 * bulge.atan();
        let middle = scale(add(a, b), 0.5);
        let half = scale(sub(b, a), 0.5);
        let left = [-half[1], half[0], 0.0];
        let center = add(middle, scale(left, 1.0 / (angle / 2.0).tan()));
        let arm = sub(a, center);
        push(Curve::Arc {
            center: placement.moved(center),
            x: placement.turned(arm),
            y: placement.turned([-arm[1], arm[0], 0.0]),
            start_angle: 0.0,
            sweep: angle,
        });
    }
}

fn spline(entity: &Entity<'_>, placement: &Placement) -> Result<Curve, DxfError> {
    let xs = entity.numbers(10)?;
    let ys = entity.numbers(20)?;
    let weights = entity.numbers(41)?;
    let knots = entity.numbers(40)?;
    let degree = entity.number(71, 3.0)? as usize;
    let points: Vec<Point> = xs
        .iter()
        .zip(&ys)
        .map(|(&x, &y)| placement.moved([x, y, 0.0]))
        .collect();
    if points.is_empty() {
        let message = "spline without control points";
        return Err(DxfError::Syntax(message.to_owned()));
    }
    let weights = (weights.len() == points.len()).then_some(weights.as_slice());
    let curve = SplineCurve::new(degree, &points, knots, weights)
        .map_err(|message| DxfError::Syntax(format!("invalid spline: {message}")))?;
    let [start, end] = curve.range();
    Ok(Curve::Spline {
        curve: Arc::new(curve),
        start,
        end,
    })
}
