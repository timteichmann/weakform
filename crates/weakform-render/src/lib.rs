//! Images of simulation results, drawn without any graphics hardware.

mod canvas;
mod color;
mod font;
mod plot;
mod png;

pub use color::Color;
pub use plot::{Arrow, Curve, Scene, Side, Triangle, View};
pub use png::write_png;

/// A picture with rows from top to bottom.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Image {
    pub width: usize,
    pub height: usize,
    pub pixels: Vec<Color>,
}
