//! Divides coupled equations into parts that can be solved one after another.

use std::collections::HashSet;

use weakform_symbolic::{Graph, Symbol};

use crate::meeting::Way;
use crate::problem::{Constraint, FieldData, Problem};

impl Problem {
    /// The equations of fields that depend on each other, in an order in which each part only
    /// needs the solutions of those before.
    ///
    /// A flow that carries heat is the first part, for example, and the heat the second one
    /// unless the flow depends on the temperature. All parts have the same fields and states.
    /// There are none if everything has to be solved at once.
    pub fn stages(&self) -> Vec<Problem> {
        let count = self.fields.len();
        if !self.distant.is_empty() || count < 2 {
            return Vec::new();
        }
        // Whether the equations of the first field contain the second one, directly or not.
        let mut needs = vec![vec![false; count]; count];
        for (field, needs) in needs.iter_mut().enumerate() {
            let mut graph = Graph::default();
            let own = self.terms.iter().filter(|term| term.test.field.0 == field);
            // The displacement determines which points meet.
            for term in own.clone() {
                if let Some(index) = term.region.meeting() {
                    match &self.meetings[index].way {
                        Way::Overlap(_) => {}
                        Way::Displacement(displacement) => needs[displacement.id().0] = true,
                        Way::Turning(turning) => {
                            turning.fields().for_each(|field| needs[field] = true);
                        }
                    }
                }
            }
            let own: Vec<_> = own.map(|term| graph.insert(&term.coefficient)).collect();
            for symbol in graph.compile(&own).symbols() {
                if let Symbol::Field(slot)
                | Symbol::Neighbor(slot)
                | Symbol::Exchange(slot)
                | Symbol::Moved(slot) = symbol
                {
                    needs[slot.field.0] = true;
                }
            }
            needs[field] = true;
        }
        for exterior in &self.exteriors {
            if let Some(slope) = exterior.slope_field() {
                let source = exterior.field().id().0;
                let needs = needs.iter_mut().filter(|needs| needs[slope.id().0]);
                needs.for_each(|needs| needs[source] = true);
            }
        }
        for middle in 0..count {
            let through = needs[middle].clone();
            for needs in needs.iter_mut().filter(|needs| needs[middle]) {
                needs
                    .iter_mut()
                    .zip(&through)
                    .for_each(|(own, other)| *own |= other);
            }
        }
        // What a field needs contains all that the fields need that it depends on.
        let solved: HashSet<usize> = self.terms.iter().map(|term| term.test.field.0).collect();
        let mut order: Vec<usize> = (0..count).filter(|field| solved.contains(field)).collect();
        order.sort_by_key(|&field| needs[field].iter().filter(|needs| **needs).count());
        let mut is_known = vec![false; count];
        let mut parts: Vec<Vec<bool>> = Vec::new();
        for field in order {
            if is_known[field] {
                continue;
            }
            let part: Vec<bool> = (0..count)
                .map(|other| needs[field][other] && needs[other][field])
                .collect();
            for (known, part) in is_known.iter_mut().zip(&part) {
                *known |= part;
            }
            // A few numbers are not worth a matrix of their own.
            let is_small = |part: &[bool]| {
                let mut fields = self.fields.iter().zip(part).filter(|(_, is_in)| **is_in);
                fields.all(|(field, _)| field.element.is_uniform())
            };
            match parts.last_mut() {
                Some(last) if is_small(last) && is_small(&part) => {
                    last.iter_mut().zip(&part).for_each(|(a, b)| *a |= b);
                }
                _ => parts.push(part),
            }
        }
        let stages = parts.iter().map(|part| self.with_equations_of(part));
        let mut stages: Vec<Problem> = stages.collect();
        if stages.len() < 2 {
            stages.clear();
        }
        stages
    }

    /// The equations of some of the fields. All others are given.
    pub(crate) fn with_equations_of(&self, fields: &[bool]) -> Problem {
        let terms = self.terms.iter().filter(|term| fields[term.test.field.0]);
        let constraints = self.constraints.iter().filter(|constraint| {
            let (Constraint::Component { field, .. }
            | Constraint::Tangential { field, .. }
            | Constraint::Point { field, .. }) = constraint;
            fields[field.id().0]
        });
        self.with_equations(terms.cloned().collect(), constraints.cloned().collect())
    }

    /// The fields that have equations. All others are given, see [`Problem::stages`].
    pub(crate) fn solved_fields(&self) -> impl Iterator<Item = &FieldData> + Clone {
        let solved: HashSet<usize> = self.terms.iter().map(|term| term.test.field.0).collect();
        let fields = self.fields.iter().enumerate();
        fields.filter_map(move |(index, field)| solved.contains(&index).then_some(field))
    }

    /// The number of unknowns of all fields that have equations.
    pub(crate) fn unknown_count(&self) -> usize {
        self.solved_fields()
            .map(|field| self.dof_range(field).len())
            .sum()
    }

    /// Whether a field has equations.
    pub fn is_solved(&self, field: crate::Field) -> bool {
        self.terms.iter().any(|term| term.test.field == field.id())
    }
}

#[cfg(test)]
mod tests {
    use weakform_mesh::{interval_mesh, rectangle_mesh};

    use crate::{Element, Field, Problem, Region};

    #[test]
    fn equations_come_after_those_they_need() {
        let mut problem = Problem::new(interval_mesh(0.0, 1.0, 2));
        let names = ["heat", "speed", "pressure", "stress"];
        let [heat, speed, pressure, stress] =
            names.map(|name| problem.add_field(name, 1, Element::Linear));
        let mut depend = |field: Field, other: Field| {
            problem.add_term(Region::Volume, field.value_slot(0), other.value(0));
        };
        depend(heat, speed);
        depend(speed, pressure);
        depend(pressure, speed);
        depend(stress, heat);
        let stages = problem.stages();
        let solved =
            |stage: &Problem| [heat, speed, pressure, stress].map(|field| stage.is_solved(field));
        let expected = [
            [false, true, true, false],
            [true, false, false, false],
            [false, false, false, true],
        ];
        assert_eq!(stages.iter().map(solved).collect::<Vec<_>>(), expected);
    }

    #[test]
    fn exchange_where_bodies_meet_needs_their_displacement() {
        let mut problem = Problem::new(rectangle_mesh([0.0; 2], [1.0; 2], [1; 2]));
        let heat = problem.add_field("heat", 1, Element::Linear);
        let shift = problem.add_field("shift", 2, Element::Linear);
        let names = ["x_min", "x_max"];
        let ends = names.map(|name| Region::Boundary(problem.mesh().boundary(name).unwrap()));
        let index = problem.add_meeting(shift, [&ends[..1], &ends[1..]]);
        let region = Region::Meeting(index, 0);
        problem.add_term(region, heat.value_slot(0), heat.value(0) - heat.neighbor(0));
        problem.add_term(Region::Volume, shift.value_slot(0), shift.value(0));
        problem.add_term(Region::Volume, shift.value_slot(1), shift.value(1));
        let stages = problem.stages();
        let solved = |stage: &Problem| [heat, shift].map(|field| stage.is_solved(field));
        let expected = [[false, true], [true, false]];
        assert_eq!(stages.iter().map(solved).collect::<Vec<_>>(), expected);
    }
}
