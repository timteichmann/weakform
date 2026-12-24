//! Images of simulation results, drawn without any graphics hardware.

mod canvas;
mod color;
mod font;
mod plot;
mod png;

pub use canvas::{Align, Canvas, Corner};
pub use color::Color;
pub use font::{STROKE_WIDTH, text_strokes, text_width};
pub use plot::{Arrow, Curves, Picture, Placement, SAMPLING, Scene, Series, Side, Triangle, View};
pub use png::write_png;

/// A picture with rows from top to bottom.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Image {
    pub width: usize,
    pub height: usize,
    pub pixels: Vec<Color>,
}
