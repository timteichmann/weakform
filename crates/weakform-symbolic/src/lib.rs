//! Scalar expressions used to describe physics.
//!
//! An [`Expr`] is built with ordinary operators from constants and [`Symbol`]s.
//! It can be differentiated exactly with respect to any symbol and compiled
//! into a [`Program`] for fast repeated evaluation. Couplings between physics
//! need no special support: one field simply appears in the expression of
//! another, and differentiation finds the resulting Jacobian block.

mod bounds;
mod complex;
mod expr;
mod graph;
mod table;

pub use bounds::Bounds;
pub use expr::{Expr, sum};
pub use graph::{Graph, LANES, Lanes, NodeId, Program};
pub use table::{Outside, Table};

/// Identifies a field (unknown function) of a problem.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct FieldId(pub usize);

/// What is taken of a field component: its value or a partial derivative.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Part {
    Value,
    /// Partial derivative along coordinate axis 0, 1 or 2.
    Derivative(usize),
    /// Time derivative of the value.
    Rate,
    /// Time derivative of a partial derivative.
    DerivativeRate(usize),
    /// The change on the way from one control volume to another, if the gradient were the
    /// same everywhere.
    Ahead,
    /// Time derivative of that.
    AheadRate,
}

impl Part {
    pub fn is_rate(self) -> bool {
        matches!(self, Part::Rate | Part::DerivativeRate(_) | Part::AheadRate)
    }

    /// Whether this only exists between control volumes.
    pub fn is_ahead(self) -> bool {
        matches!(self, Part::Ahead | Part::AheadRate)
    }

    /// The time derivative of a part that is none itself.
    pub fn to_rate(self) -> Option<Part> {
        match self {
            Part::Value => Some(Part::Rate),
            Part::Derivative(axis) => Some(Part::DerivativeRate(axis)),
            Part::Ahead => Some(Part::AheadRate),
            _ => None,
        }
    }
}

/// The value or a partial derivative of one component of a field.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Slot {
    pub field: FieldId,
    pub component: usize,
    pub part: Part,
}

/// A quantity whose value is only known at evaluation time.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Symbol {
    /// Spatial coordinate along axis 0, 1 or 2.
    Coordinate(usize),
    /// Component of the outward unit normal; only defined on boundaries.
    Normal(usize),
    Field(Slot),
    /// A field on the other side of a facet between two cells.
    Neighbor(Slot),
    /// The way along an axis from the center of a control volume to that of its neighbor,
    /// or between the initial places of points where two bodies meet.
    Offset(usize),
    /// Where two bodies meet, the initial normal of the second surface as seen from the
    /// second body. It is the same on both sides.
    SecondNormal(usize),
    /// A length that characterizes the size of the current cell.
    CellSize,
    /// The size of a cell of a surface in space, or of a facet where a field lives that only
    /// exists on boundaries. The following ones belong to the same places.
    SurfaceSize,
    /// What passes a face between two control volumes per area for a difference of one between
    /// their values and a diffusivity of one, according to linear elements.
    Conductance,
    /// Curvature of the surface at a cell, from the angles to the adjacent ones.
    CellBend,
    /// A component of one of the two axes of a cell of a surface in space. The first index is
    /// that of the axis.
    CellAxis(usize, usize),
    /// The slope along the first axis of the coordinate along the second one, if it is
    /// interpolated between the corners of the current cell.
    CornerSlope(usize, usize),
    /// An entry of the metric of the current cell, which is large along its short sides.
    CellMetric(usize, usize),
    Time,
    /// The root of -1 in formulas of quantities that oscillate. It has no value of its own, see
    /// [`Expr::complex_parts`].
    ImaginaryUnit,
    /// The size of small oscillations around an operating point. It has no value of its own:
    /// it is 0 at that point, and the derivative by it gives what makes everything oscillate.
    Disturbance,
    /// That of an oscillating state, or 0 for others.
    AngularFrequency,
    /// The time since the previous step.
    TimeStep,
    /// 1 during a gradual approach to a stationary solution and 0 otherwise.
    Approach,
    /// The part of loads on a path along which they rise, or 1.
    LoadShare,
    /// An unknown of a point that moves through the mesh. It has no value elsewhere.
    Own(usize),
    /// 1 in the domain with this index and 0 elsewhere.
    Domain(usize),
    /// The same for the cell on the other side of a facet.
    NeighborDomain(usize),
    /// What passes a face between control volumes per area according to the balance of a
    /// field in the cells around it. Its derivatives are not known.
    Exchange(Slot),
    /// What becomes of control volumes and their faces when the vertices of the mesh are
    /// displaced by a field. Its derivatives are not known.
    ///
    /// On faces, a value is a component of the current area with its normal, and a rate the
    /// volume over which the face sweeps per time, beyond that with the mean velocity of the
    /// vertices on both sides. In volumes, a value is the current size and a rate its growth.
    /// All are compared to the initial size.
    Moved(Slot),
    /// 1 on the boundary with this index and 0 elsewhere.
    Boundary(usize),
}
