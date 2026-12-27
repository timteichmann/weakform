//! Removes edges that divide plane faces for no reason.
//!
//! Where solids are combined, the edges of each one divide the faces of all others. Edges with
//! the same face on both sides mean nothing afterwards, but a circle that touches a straight
//! edge would leave corners without an angle, which no mesh can fill.

use weakform_geometry::hash::{HashMap, HashSet};
use weakform_geometry::{EdgeUse, Solid, Surface};

/// Joins neighboring parts of the same plane face. `origins` tells for each face which one it
/// is a part of.
pub(crate) fn undivide(solid: &mut Solid, origins: &[usize]) {
    let mut body_of = vec![0; solid.faces.len()];
    for (index, body) in solid.bodies.iter().enumerate() {
        body.faces.iter().for_each(|&face| body_of[face] = index);
    }
    let mut uses: Vec<Vec<usize>> = vec![Vec::new(); solid.edges.len()];
    for (index, face) in solid.faces.iter().enumerate() {
        let edges = face.loops.iter().flatten();
        edges.for_each(|current| uses[current.edge].push(index));
    }
    // An edge is needed if anything else than two parts of a face meets there in any body.
    let mut neighbors: Vec<Option<Vec<[usize; 2]>>> = Vec::with_capacity(uses.len());
    for faces in &mut uses {
        faces.sort_by_key(|&face| body_of[face]);
        let pairs = faces.chunk_by(|&a, &b| body_of[a] == body_of[b]);
        let pairs = pairs.map(|faces| match *faces {
            [a, b] if a != b => {
                let is_plane = matches!(solid.faces[a].surface, Surface::Plane { .. });
                (is_plane && origins[a] == origins[b]).then_some([a, b])
            }
            _ => None,
        });
        neighbors.push(pairs.collect());
    }
    // Faces whose parts cannot be joined to a clear outline keep all their edges.
    let mut kept: HashSet<usize> = HashSet::default();
    let groups = loop {
        let mut group: Vec<usize> = (0..solid.faces.len()).collect();
        let mut is_removed = vec![false; solid.edges.len()];
        for (edge, pairs) in neighbors.iter().enumerate() {
            let Some(pairs) = pairs.as_ref().filter(|pairs| !pairs.is_empty()) else {
                continue;
            };
            if pairs.iter().flatten().any(|face| kept.contains(face)) {
                continue;
            }
            is_removed[edge] = true;
            for pair in pairs {
                let [a, b] = pair.map(|face| group[face]);
                let [first, last] = [a.min(b), a.max(b)];
                group
                    .iter_mut()
                    .filter(|g| **g == last)
                    .for_each(|g| *g = first);
            }
        }
        let mut members: HashMap<usize, Vec<usize>> = HashMap::default();
        for (face, &first) in group.iter().enumerate() {
            members.entry(first).or_default().push(face);
        }
        members.retain(|_, faces| faces.len() > 1);
        let mut outlines: HashMap<usize, Vec<Vec<EdgeUse>>> = HashMap::default();
        let count = kept.len();
        for (&first, faces) in &members {
            let loops = faces.iter().flat_map(|&face| &solid.faces[face].loops);
            let edges = loops.flatten().map(|current| current.edge);
            let edges: Vec<usize> = edges.filter(|&edge| !is_removed[edge]).collect();
            match outline(solid, &edges) {
                Some(loops) => drop(outlines.insert(first, loops)),
                None => kept.extend(faces),
            }
        }
        if kept.len() == count {
            break (group, outlines);
        }
    };
    let (group, mut outlines) = groups;
    if outlines.is_empty() {
        return;
    }
    for (&first, loops) in &mut outlines {
        solid.faces[first].loops = std::mem::take(loops);
    }
    // Only the first part of each group remains.
    let mut numbers = vec![None; solid.faces.len()];
    let mut faces = Vec::new();
    for (index, face) in std::mem::take(&mut solid.faces).into_iter().enumerate() {
        if group[index] == index {
            numbers[index] = Some(faces.len());
            faces.push(face);
        }
    }
    solid.faces = faces;
    for body in &mut solid.bodies {
        body.faces = body
            .faces
            .iter()
            .filter_map(|&face| numbers[face])
            .collect();
    }
}

/// Closed loops of edges, if exactly two of them meet at each vertex.
fn outline(solid: &Solid, edges: &[usize]) -> Option<Vec<Vec<EdgeUse>>> {
    let mut at: HashMap<usize, Vec<usize>> = HashMap::default();
    for &edge in edges {
        let vertices = solid.edges[edge].vertices;
        vertices
            .iter()
            .for_each(|&vertex| at.entry(vertex).or_default().push(edge));
    }
    if edges.is_empty() || at.values().any(|edges| edges.len() != 2) {
        return None;
    }
    let mut is_done: HashSet<usize> = HashSet::default();
    let mut loops = Vec::new();
    for &start in edges {
        let mut path = Vec::new();
        let (mut edge, mut vertex) = (start, solid.edges[start].vertices[0]);
        while is_done.insert(edge) {
            let [a, b] = solid.edges[edge].vertices;
            let reversed = a != vertex;
            path.push(EdgeUse { edge, reversed });
            vertex = if reversed { a } else { b };
            let next = at[&vertex].iter().copied().find(|&next| next != edge);
            edge = next.unwrap_or(edge);
        }
        if !path.is_empty() {
            loops.push(path);
        }
    }
    Some(loops)
}
