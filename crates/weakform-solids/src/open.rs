//! Divides faces that run around closed surfaces and have openings.
//!
//! The mesher has to cut such faces open, which would fail at openings in the way.
//! Faces are also divided along sharp edges, which the mesh has to follow.

use std::collections::BTreeSet;

use weakform_geometry::vector::distance;
use weakform_geometry::{Curve, Edge, Surface};

use crate::curves::{Bounds, crossings, portion};
use crate::join::Joiner;
use crate::prepare::{Part, Prepared};
use crate::region::{Place, Region, divide};

pub(crate) fn open(prepared: Prepared, tolerance: f64) -> Result<Prepared, String> {
    let prepared = divide_along(prepared, tolerance, Region::pole_curves)?;
    let prepared = divide_along(prepared, tolerance, Region::crease_curves)?;
    divide_along(prepared, tolerance, Region::dividing_curves)
}

/// Divides all parts along the curves that `choose` returns for each.
fn divide_along(
    prepared: Prepared,
    tolerance: f64,
    choose: fn(&Region) -> Vec<Curve>,
) -> Result<Prepared, String> {
    let is_candidate = |part: &Part| match part.surface {
        Surface::Plane(_) | Surface::Sphere { .. } => false,
        Surface::Cylinder { .. } | Surface::Cone(_) => part.loops.len() > 1,
        Surface::Torus { .. } | Surface::Patch(_) => !part.loops.is_empty(),
    };
    if !prepared.parts.iter().any(is_candidate) {
        return Ok(prepared);
    }
    let mut joiner = Joiner::unconnected(prepared, tolerance);
    for index in 0..joiner.parts.len() {
        if is_candidate(&joiner.parts[index]) {
            add_curves(&mut joiner, index, choose)?;
        }
    }
    let mut parts = Vec::new();
    for (part, inner) in joiner.parts.iter().zip(&joiner.inner) {
        if inner.is_empty() {
            parts.push(part.clone());
            continue;
        }
        let region = Region::new(&part.surface, &part.loops, &joiner.edges, tolerance)?;
        let inner = inner.iter().copied().collect();
        let areas = divide(&[region], &inner, &joiner.edges, tolerance)?;
        parts.extend(areas.into_iter().map(|area| Part {
            loops: area.loops,
            ..part.clone()
        }));
    }
    let mut result = Prepared {
        vertices: joiner.vertices,
        edges: joiner.edges,
        origins: joiner.origins,
        parts,
    };
    result.remove_unused();
    Ok(result)
}

/// Adds edges inside of a part that divide it where this is necessary.
fn add_curves(
    joiner: &mut Joiner,
    index: usize,
    choose: fn(&Region) -> Vec<Curve>,
) -> Result<(), String> {
    let tolerance = joiner.tolerance;
    let part = joiner.parts[index].clone();
    let region = Region::new(&part.surface, &part.loops, &joiner.edges, tolerance)?;
    let curves = choose(&region);
    let mut stops: Vec<Vec<(f64, usize)>> = vec![Vec::new(); curves.len()];
    for a in 0..curves.len() {
        for b in 0..a {
            for [s, t] in crossings(&curves[a], &curves[b], tolerance) {
                let vertex = joiner.vertex_at(curves[a].point(s));
                add_stop(&mut stops[a], s, vertex);
                add_stop(&mut stops[b], t, vertex);
            }
        }
    }
    let mut splits = vec![Vec::new(); joiner.edges.len()];
    let edges: BTreeSet<usize> = part.loops.iter().flatten().map(|e| e.edge).collect();
    for (curve, stops) in curves.iter().zip(&mut stops) {
        let bounds = Bounds::of_curve(curve, tolerance);
        for &edge in &edges {
            let other = joiner.edges[edge].curve.clone();
            if !bounds.overlaps(&Bounds::of_curve(&other, tolerance)) {
                continue;
            }
            for [s, t] in crossings(curve, &other, tolerance) {
                let vertex = joiner.vertex_at(other.point(t));
                add_stop(stops, s, vertex);
                if !joiner.edges[edge].vertices.contains(&vertex) {
                    add_stop(&mut splits[edge], t, vertex);
                }
            }
        }
    }
    joiner.split_edges(splits);
    for (curve, mut stops) in curves.iter().zip(stops) {
        stops.sort_by(|a, b| a.0.total_cmp(&b.0));
        if distance(curve.point(0.0), curve.point(1.0)) <= tolerance {
            if stops.is_empty() {
                stops.push((0.0, joiner.vertex_at(curve.point(0.0))));
            }
            stops.extend(stops.first().map(|&(t, vertex)| (t + 1.0, vertex)));
        }
        for ends in stops.windows(2) {
            let ((from, start), (to, end)) = (ends[0], ends[1]);
            let piece = portion(curve, from, to);
            if region.locate(piece.point(0.5)) == Place::Inside {
                joiner.inner[index].insert(joiner.edges.len());
                joiner.edges.push(Edge {
                    curve: piece,
                    vertices: [start, end],
                    mesh_size: None,
                });
                joiner.origins.push(None);
            }
        }
    }
    Ok(())
}

fn add_stop(stops: &mut Vec<(f64, usize)>, t: f64, vertex: usize) {
    if stops.iter().all(|stop| stop.1 != vertex) {
        stops.push((t, vertex));
    }
}

/// A place far from all given ones, where coordinates repeat after a period.
pub(crate) fn widest_gap(places: &[f64], period: f64, avoided: Option<f64>) -> Option<f64> {
    let mut sorted: Vec<f64> = places.iter().map(|x| x.rem_euclid(period)).collect();
    sorted.sort_by(f64::total_cmp);
    let first = *sorted.first()?;
    sorted.push(first + period);
    let gaps = sorted.windows(2).flat_map(|ends| {
        // Wide gaps have room for several lines.
        [0.25_f64, 0.5, 0.75].map(|part| {
            let width = ends[1] - ends[0];
            (part.min(1.0 - part) * width, ends[0] + part * width)
        })
    });
    let is_allowed = |place: f64| {
        avoided.is_none_or(|other| {
            let turns = (place - other) / period;
            (turns - turns.round()).abs() > 0.2
        })
    };
    let allowed = gaps.filter(|gap| is_allowed(gap.1));
    let best = allowed.max_by(|a, b| a.0.total_cmp(&b.0))?;
    Some(best.1)
}

/// A curve in the chart of a surface.
pub(crate) fn chart_line(
    surface: &Surface,
    chart: &weakform_geometry::Chart,
    ends: [[f64; 2]; 2],
) -> Curve {
    match surface {
        Surface::Cylinder { .. } | Surface::Cone(_) => Curve::Line {
            start: chart.point(ends[0]),
            end: chart.point(ends[1]),
        },
        _ => Curve::OnSurface {
            chart: chart.clone(),
            start: ends[0],
            end: ends[1],
        },
    }
}
