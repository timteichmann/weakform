//! Combines solids and connects them where they touch.

mod combine;
mod copies;
mod curves;
mod intersect;
mod join;
mod open;
mod parallel;
mod prepare;
mod region;
mod shapes;
mod undivide;

pub use combine::{combine, difference, intersection, together, union};
pub use copies::{PartCopy, find_copies};
pub use prepare::{Part, Prepared, prepare};
pub use shapes::{block, cone, cylinder, sphere, torus};
