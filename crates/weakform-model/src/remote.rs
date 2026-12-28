//! Sections such as `[remote.a]`: forces and moments at a point that boundaries of a solid
//! take up, for example those of a shaft that is not part of the model.
//!
//! The boundaries either share a load without becoming stiffer, or move like a rigid body.
//! Then its movement is a set of single unknowns, and the boundaries are tied to it in a weak
//! sense, consistently and symmetrically.

use weakform_fem::{Element, Field, Region, cell_size};
use weakform_mesh::BoundaryId;
use weakform_physics::add_force;
use weakform_symbolic::{Expr, Symbol, sum};

use crate::ModelError;
use crate::document::{Entry, Section};
use crate::periodic::total_area;
use crate::physics::{Active, Body, touches};
use crate::setup::{Setup, components, is_name};

/// Springs between the boundary and the rigid body, compared to the stiffness of the cells.
/// About twice of what quadratic elements need.
const STIFFNESS: f64 = 20.0;

pub(crate) struct Remote<'a> {
    section: &'a Section,
    boundaries: Vec<BoundaryId>,
    point: [f64; 3],
    /// The movement of a rigid body, or none if the boundaries share the load.
    body: Option<Rigid>,
}

struct Rigid {
    /// The displacement of the point along each axis, and the angles around the axes, where
    /// they exist.
    shift: [Option<Field>; 3],
    tilt: [Option<Field>; 3],
    /// Unknown forces and moments with the movement that they enforce.
    supports: Vec<(Field, Field, Expr)>,
}

impl Rigid {
    pub fn fields(&self) -> impl Iterator<Item = Field> {
        let movement = self.shift.iter().chain(&self.tilt).flatten().copied();
        movement.chain(self.supports.iter().map(|(force, ..)| *force))
    }
}

/// Which displacements and rotations of a body exist, by axis.
fn freedom(setup: &Setup<'_>) -> [[bool; 3]; 2] {
    match setup.problem.dimension() {
        3 => [[true; 3]; 2],
        _ if setup.is_axisymmetric() => [[false, true, false], [false; 3]],
        _ => [[true, true, false], [false, false, true]],
    }
}

/// The values of an entry for all axes that exist.
fn vector(
    entry: Option<&Entry>,
    is_there: [bool; 3],
    read: impl Fn(&Entry, usize) -> Result<Vec<Option<Expr>>, ModelError>,
) -> Result<[Option<Expr>; 3], ModelError> {
    let mut result = [None, None, None];
    let Some(entry) = entry else {
        return Ok(result);
    };
    let count = is_there.iter().filter(|&&is_there| is_there).count();
    if count == 0 {
        return Err(entry.error("Not available with axial symmetry"));
    }
    let places = (0..3).filter(|&i| is_there[i]);
    for (i, value) in places.zip(read(entry, count)?) {
        result[i] = value;
    }
    Ok(result)
}

pub(crate) fn create_remotes<'a>(
    setup: &mut Setup<'a>,
    solid: Option<&Active<'_>>,
) -> Result<Vec<Remote<'a>>, ModelError> {
    let mut remotes = Vec::new();
    for section in setup.document.subsections("remote") {
        let name = &section.path[1];
        let failed = |message: String| Err(ModelError::new(section.line, message));
        if !is_name(name) {
            return failed(format!("Invalid name of remote load: \"{name}\""));
        }
        let Some(solid) = solid else {
            return failed("[remote] requires [solid]".to_owned());
        };
        let dimension = setup.problem.dimension();
        if dimension == 1 {
            return failed("[remote] requires a 2D or 3D model".to_owned());
        }
        let boundaries = setup.boundary_list(section.require("boundaries")?)?;
        let mut point = [0.0; 3];
        if let Some(entry) = section.get("point") {
            if setup.is_axisymmetric() {
                return Err(entry.error("Not available with axial symmetry"));
            }
            point[..dimension].copy_from_slice(&entry.numbers(&setup.given, dimension)?);
        }
        let given = ["displacement", "rotation"].map(|key| section.get(key));
        let mut body = None;
        if let Some(entry) = section.get("rigid") {
            entry.switch()?;
            if let Some(entry) = solid.section.get("large_deformation") {
                return Err(entry.error("Not compatible with \"rigid\" in [remote]"));
            }
            body = Some(create_rigid(setup, name, given)?);
        } else if let Some(entry) = given.into_iter().flatten().next() {
            return Err(entry.error("\"rigid\" required"));
        } else if ["force", "moment"]
            .iter()
            .all(|key| section.get(key).is_none())
        {
            return failed(format!(
                "[{}] without effect; \"force\", \"moment\" or \"rigid\" required",
                section.name()
            ));
        }
        remotes.push(Remote {
            section,
            boundaries,
            point,
            body,
        });
    }
    Ok(remotes)
}

fn create_rigid(
    setup: &mut Setup<'_>,
    name: &str,
    given: [Option<&Entry>; 2],
) -> Result<Rigid, ModelError> {
    let freedom = freedom(setup);
    let constants = setup.given.clone();
    let read = |entry: &Entry, count| components(entry, &constants, count);
    let mut supports = Vec::new();
    let axes = setup.axes().to_vec();
    let create = |setup: &mut Setup<'_>, quantity: &str, axis: usize| {
        // The one around which a plane turns has no name of its own.
        let axis = axes.get(axis).copied().unwrap_or("z");
        let key = format!("{quantity}_{axis}_{name}");
        let field = setup.problem.add_field(&key, 1, Element::Uniform);
        setup.define(&key, field.value(0))?;
        setup.global_names.insert(key, field.value(0));
        Ok::<Field, ModelError>(field)
    };
    let mut movement = [[None; 3]; 2];
    let quantities = [("shift", "force"), ("tilt", "moment")];
    for (kind, (quantity, reaction)) in quantities.into_iter().enumerate() {
        let values = vector(given[kind], freedom[kind], read)?;
        for (axis, value) in values.into_iter().enumerate() {
            if !freedom[kind][axis] {
                continue;
            }
            let field = create(setup, quantity, axis)?;
            movement[kind][axis] = Some(field);
            if let Some(value) = value {
                supports.push((create(setup, reaction, axis)?, field, value));
            }
        }
    }
    let [shift, tilt] = movement;
    Ok(Rigid {
        shift,
        tilt,
        supports,
    })
}

impl Remote<'_> {
    /// All single unknowns.
    pub fn fields(&self) -> Vec<Field> {
        self.body.iter().flat_map(Rigid::fields).collect()
    }

    pub fn add(
        &self,
        setup: &mut Setup<'_>,
        solid: &Active<'_>,
        body: &Body,
    ) -> Result<(), ModelError> {
        let [shifts, tilts] = freedom(setup);
        let mut names = setup.given.clone();
        names.extend(setup.global_names.clone());
        let read = |entry: &Entry, count| {
            let values = entry.formulas(&names, count)?;
            Ok(values.into_iter().map(Some).collect())
        };
        let force = vector(self.section.get("force"), shifts, read)?;
        let moment = vector(self.section.get("moment"), tilts, read)?;
        let mut regions = Vec::new();
        for &boundary in &self.boundaries {
            // Reports boundaries away from the solid.
            setup.sides(self.section.line, boundary, &solid.domains)?;
            for &domain in &solid.domains {
                if touches(setup, boundary, domain) {
                    regions.push((Region::Side(boundary, domain), domain));
                }
            }
        }
        match &self.body {
            Some(rigid) => {
                for &(region, domain) in &regions {
                    let mut found = body.materials.iter().filter(|(other, ..)| *other == domain);
                    let (_, stress, stiffness) = found.next().expect("the solid is active there");
                    self.tie(setup, solid, rigid, region, stress, stiffness);
                }
                let volume = total_area(setup, &[Region::Volume])?;
                let mut add = |field: Field, value: Expr| {
                    let slot = field.value_slot(0);
                    setup.problem.add_term(Region::Volume, slot, value / volume);
                };
                let fields = rigid.shift.iter().chain(&rigid.tilt);
                for (field, load) in fields.zip(force.into_iter().chain(moment)) {
                    if let (Some(field), Some(load)) = (field, load) {
                        add(*field, -load);
                    }
                }
                for (reaction, field, value) in &rigid.supports {
                    add(*field, -reaction.value(0));
                    add(*reaction, value - field.value(0));
                }
                Ok(())
            }
            None => self.share(setup, solid, force, moment),
        }
    }

    /// Ties a boundary to a rigid body.
    fn tie(
        &self,
        setup: &mut Setup<'_>,
        solid: &Active<'_>,
        rigid: &Rigid,
        region: Region,
        stress: &weakform_physics::Tensor,
        stiffness: &Expr,
    ) {
        let displacement = solid.field;
        let dimension = setup.problem.dimension();
        let value = |field: Option<Field>| field.map_or(0.0.into(), |field| field.value(0));
        let arm = [0, 1, 2].map(|i| Expr::coordinate(i) - self.point[i]);
        let turned = |i: usize| {
            let (j, k) = ((i + 1) % 3, (i + 2) % 3);
            let part = |a: usize, b: usize| match rigid.tilt[a] {
                Some(tilt) => tilt.value(0) * &arm[b],
                None => 0.0.into(),
            };
            part(j, k) - part(k, j)
        };
        // Half of the energy of the springs, and the work of the stress. Their derivatives are
        // the terms of all unknowns.
        let mut energy = Expr::constant(0.0);
        let spring = STIFFNESS * stiffness / cell_size();
        for (i, row) in stress.iter().enumerate().take(dimension) {
            let difference = displacement.value(i) - value(rigid.shift[i]) - turned(i);
            let force = sum((0..dimension).map(|j| &row[j] * Expr::normal(j)));
            energy = energy + 0.5 * &spring * difference.pow(2.0) - force * difference;
        }
        let mut slots = Vec::new();
        for i in 0..dimension {
            slots.push(displacement.value_slot(i));
            slots.extend((0..dimension).map(|j| displacement.derivative_slot(i, j)));
        }
        let movement = rigid.shift.iter().chain(&rigid.tilt).flatten();
        slots.extend(movement.map(|field| field.value_slot(0)));
        for slot in slots {
            let change = energy.derivative(Symbol::Field(slot));
            setup.problem.add_term(region, slot, change);
        }
    }

    /// Spreads a load over the boundaries as a force per area that changes linearly.
    fn share(
        &self,
        setup: &mut Setup<'_>,
        solid: &Active<'_>,
        force: [Option<Expr>; 3],
        moment: [Option<Expr>; 3],
    ) -> Result<(), ModelError> {
        let dimension = setup.problem.dimension();
        let [force, moment] = [force, moment].map(|v| v.map(|x| x.unwrap_or_else(|| 0.0.into())));
        let mut places = Vec::new();
        for &boundary in &self.boundaries {
            places.extend(setup.sides(self.section.line, boundary, &solid.domains)?);
        }
        let area = total_area(setup, &places)?;
        let state = setup.problem.zero_state();
        let mean = |expr: &Expr| -> Result<f64, ModelError> {
            let parts = places.iter();
            let parts = parts.map(|&region| setup.problem.integrate(&state, region, expr, 4));
            let total: Result<f64, _> = parts.sum();
            let total = total.map_err(|error| ModelError::general(error.to_string()))?;
            Ok(total / area)
        };
        let mut center = [0.0; 3];
        for (i, center) in center.iter_mut().enumerate().take(dimension) {
            *center = mean(&Expr::coordinate(i))?;
        }
        let arm = [0, 1, 2].map(|i| match i < dimension {
            true => Expr::coordinate(i) - center[i],
            false => 0.0.into(),
        });
        let offset: [f64; 3] = std::array::from_fn(|i| match i < dimension {
            true => self.point[i] - center[i],
            false => 0.0,
        });
        let is_axisymmetric = setup.is_axisymmetric();
        // The moment around the center of the area, and the density of its moments of inertia.
        let moment: [Expr; 3] = std::array::from_fn(|i| {
            let (j, k) = ((i + 1) % 3, (i + 2) % 3);
            &moment[i] + offset[j] * &force[k] - offset[k] * &force[j]
        });
        let mut inertia = [[0.0; 3]; 3];
        let square = sum(arm.iter().map(|x| x * x));
        for i in 0..3 {
            for j in 0..3 {
                let own = if i == j { square.clone() } else { 0.0.into() };
                inertia[i][j] = area * mean(&(own - &arm[i] * &arm[j]))?;
            }
        }
        let turning = if is_axisymmetric {
            [0.0, 0.0, 0.0].map(Expr::constant)
        } else {
            solve(&inertia, &moment, dimension).ok_or_else(|| {
                let message = "Boundaries on a line cannot take up a moment around it";
                ModelError::new(self.section.line, message)
            })?
        };
        let load: Vec<Expr> = (0..dimension)
            .map(|i| {
                let (j, k) = ((i + 1) % 3, (i + 2) % 3);
                &force[i] / area + &turning[j] * &arm[k] - &turning[k] * &arm[j]
            })
            .collect();
        for region in places {
            add_force(&mut setup.problem, region, solid.field, &load);
        }
        Ok(())
    }
}

/// Solves `matrix * x = right`. In a plane, only the last equation counts.
fn solve(matrix: &[[f64; 3]; 3], right: &[Expr; 3], dimension: usize) -> Option<[Expr; 3]> {
    if dimension == 2 {
        let value = &right[2] / matrix[2][2];
        return Some([0.0.into(), 0.0.into(), value]);
    }
    let [a, b, c] = matrix;
    let minor = |p: &[f64; 3], q: &[f64; 3]| {
        [
            p[1] * q[2] - p[2] * q[1],
            p[2] * q[0] - p[0] * q[2],
            p[0] * q[1] - p[1] * q[0],
        ]
    };
    let rows = [minor(b, c), minor(c, a), minor(a, b)];
    let determinant: f64 = a.iter().zip(&rows[0]).map(|(x, y)| x * y).sum();
    let scale = a[0].max(b[1]).max(c[2]).powi(3);
    if determinant <= 1e-9 * scale {
        return None;
    }
    // The matrix is symmetric, so these are its columns as well.
    Some(std::array::from_fn(|i| {
        sum((0..3).map(|j| rows[j][i] / determinant * right[j].clone()))
    }))
}
