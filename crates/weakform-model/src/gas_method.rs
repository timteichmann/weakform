//! Which equations suit a gas, if the model does not tell.
//!
//! On the same mesh, elements with slopes describe smooth flow better than control volumes.
//! Those are more reliable where shocks may arise, and need far fewer unknowns in space.

use std::collections::HashSet;

use weakform_fem::Element;
use weakform_mesh::DomainId;
use weakform_symbolic::{Expr, Graph, Symbol};

use crate::ModelError;
use crate::document::{Entry, Section};
use crate::formula::Names;
use crate::physics::conditions;
use crate::setup::{Setup, Target};

/// Mach number from which a flow around obstacles may become faster than sound. Own value.
const TRANSONIC: f64 = 0.8;

/// The element for the conserved quantities as given by the model, or the one that suits it.
pub(crate) fn choose_element(
    setup: &mut Setup<'_>,
    section: &Section,
    domains: &[DomainId],
    (heat_capacity_ratio, is_mixture): (f64, bool),
) -> Result<Element, ModelError> {
    for key in ["method", "order"] {
        if let Some(entry) = section.get(key).filter(|_| is_mixture)
            && !matches!(entry.value.as_str(), "volumes" | "1")
        {
            return Err(entry.error("Mixtures require \"method = volumes\""));
        }
    }
    let has_volumes = match section.get("method") {
        None => None,
        Some(entry) => match entry.value.as_str() {
            "elements" => Some(false),
            "volumes" => Some(true),
            _ => return Err(entry.error("Valid values: \"elements\", \"volumes\"")),
        },
    };
    if let Some(entry) = section.get("order") {
        return match (entry.value.as_str(), has_volumes) {
            ("1", Some(true)) => Ok(Element::Linear),
            ("1", None) if is_mixture => Ok(Element::Linear),
            (_, Some(true)) => Err(entry.error("\"method = volumes\" requires order 1")),
            ("0", _) => Ok(Element::Constant),
            ("1", _) => Ok(Element::DiscontinuousLinear),
            _ => Err(entry.error("Valid values: 0, 1")),
        };
    }
    if let Some(has_volumes) = has_volumes {
        return Ok(match has_volumes {
            true => Element::Linear,
            false => Element::DiscontinuousLinear,
        });
    }
    if setup.has_operating_point {
        // The derivatives of control volumes are only known roughly.
        let text = "[gas]: linear elements (operating point)";
        setup.method_notes.push(text.to_owned());
        return Ok(Element::DiscontinuousLinear);
    }
    let reason = if section.get("turbulent").is_some() {
        Some("turbulent flow")
    } else if is_mixture {
        Some("mixture")
    } else if setup.problem.dimension() == 3 {
        Some("3D")
    } else {
        reason_for_volumes(setup, section, domains, heat_capacity_ratio)?
    };
    let (element, text) = match reason {
        Some(reason) => (Element::Linear, format!("control volumes ({reason})")),
        None => (
            Element::DiscontinuousLinear,
            "linear elements (subsonic flow)".to_owned(),
        ),
    };
    setup.method_notes.push(format!("[gas]: {text}"));
    Ok(element)
}

/// Whether shocks may arise from what the model gives.
fn reason_for_volumes(
    setup: &Setup<'_>,
    section: &Section,
    domains: &[DomainId],
    ratio: f64,
) -> Result<Option<&'static str>, ModelError> {
    let mesh = setup.problem.mesh();
    // Quantities of the gas itself are not known yet.
    let mut names = setup.given.clone();
    let own = ["rho", "p", "T", "T_gas", "speed", "mach"].map(str::to_owned);
    let velocities = setup.axes().iter().map(|axis| format!("v{axis}"));
    for name in own.into_iter().chain(velocities) {
        names.insert(name, f64::NAN.into());
    }
    setup.define_normal(&mut names);
    let cells = (0..mesh.cell_count()).filter(|&cell| domains.contains(&mesh.cell_domain(cell)));
    let inside: HashSet<usize> = cells
        .flat_map(|cell| mesh.cell_vertices(cell))
        .copied()
        .collect();
    let mut found = Extremes::default();
    if let Some(entry) = section.get("initial") {
        found.add(setup, (entry, &names), &inside, ratio);
    }
    for (section, target) in conditions(setup, "gas")? {
        let entries = ["state", "pressure", "total_pressure"].map(|key| section.get(key));
        let given = entries.into_iter().flatten().next();
        let (Some(entry), Target::Boundaries(ids)) = (given, &target) else {
            continue;
        };
        let facets = mesh.boundary_facets().iter();
        let facets = facets.filter(|facet| ids.contains(&facet.boundary));
        let corners = facets.flat_map(|facet| {
            let vertices = mesh.cell_vertices(facet.cell);
            let own = weakform_mesh::facet_vertices(mesh.dimension(), facet.facet).iter();
            own.map(|&corner| vertices[corner])
        });
        found.add(setup, (entry, &names), &corners.collect(), ratio);
    }
    // A gas can accelerate to the speed of sound if the pressure falls by this factor.
    let critical = ((ratio + 1.0) / 2.0).powf(ratio / (ratio - 1.0));
    Ok(if found.mach >= TRANSONIC {
        Some("transonic or supersonic flow")
    } else if found.highest >= critical * found.lowest {
        Some("large pressure ratio")
    } else {
        None
    })
}

/// The largest Mach number and the range of the pressure.
struct Extremes {
    mach: f64,
    lowest: f64,
    highest: f64,
}

impl Default for Extremes {
    fn default() -> Self {
        Extremes {
            mach: 0.0,
            lowest: f64::INFINITY,
            highest: 0.0,
        }
    }
}

impl Extremes {
    /// Considers a state given by density, velocity and pressure at some vertices, or only the
    /// pressure.
    fn add(
        &mut self,
        setup: &Setup<'_>,
        (entry, names): (&Entry, &Names),
        vertices: &HashSet<usize>,
        ratio: f64,
    ) {
        let count = match entry.key.as_str() {
            "pressure" | "total_pressure" => 1,
            _ => setup.problem.dimension() + 2,
        };
        // Errors in the formulas are reported where they are used.
        let Ok(values) = entry.formulas(names, count) else {
            return;
        };
        let pressure = &values[count - 1];
        let mach: Expr = match count {
            1 => 0.0.into(),
            _ => {
                let squares = values[1..count - 1].iter().map(|v| v.pow(2.0));
                &values[0] * weakform_symbolic::sum(squares) / (ratio * pressure)
            }
        };
        let mut graph = Graph::default();
        let outputs = [graph.insert(&mach), graph.insert(pressure)];
        let program = graph.compile(&outputs);
        let mut registers = Vec::new();
        for &vertex in vertices {
            let place = setup.problem.mesh().vertices()[vertex];
            let inputs = program.symbols().iter().map(|symbol| match *symbol {
                Symbol::Coordinate(axis) => place[axis],
                Symbol::Time => 0.0,
                _ => f64::NAN,
            });
            let inputs: Vec<f64> = inputs.collect();
            let mut results = [0.0; 2];
            program.evaluate(&inputs, &mut registers, &mut results);
            // Both ignore what is not known.
            self.mach = self.mach.max(results[0].max(0.0).sqrt());
            self.lowest = self.lowest.min(results[1]);
            self.highest = self.highest.max(results[1]);
        }
    }
}
