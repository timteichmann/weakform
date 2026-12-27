//! Threads and vector instructions for numerical work.
//!
//! All functions are safe to use. The unsafe code they need stays in this crate.

mod level;
mod memory;
mod pool;
mod product;
mod real;
mod vector;

pub use memory::release_freed_memory;
pub use pool::{for_each_chunk, help_while, map, run, thread_count};
pub use product::{Left, Right, subtract_product, subtract_symmetric_product};
pub use real::Real;
pub use vector::{add_scaled, dot, gather_dot, vectorized};
