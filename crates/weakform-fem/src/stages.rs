//! Divides coupled equations into parts that can be solved one after another.

use std::collections::HashSet;

use weakform_symbolic::{Graph, Symbol};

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
            let own: Vec<_> = own.map(|term| graph.insert(&term.coefficient)).collect();
            for symbol in graph.compile(&own).symbols() {
                if let Symbol::Field(slot) | Symbol::Neighbor(slot) | Symbol::Exchange(slot) =
                    symbol
                {
                    needs[slot.field.0] = true;
                }
            }
            needs[field] = true;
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
        let mut stages = Vec::new();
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
            stages.push(self.with_equations_of(&part));
        }
        if stages.len() < 2 {
            stages.clear();
        }
        stages
    }

    fn with_equations_of(&self, fields: &[bool]) -> Problem {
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
    use weakform_mesh::interval_mesh;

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
}
