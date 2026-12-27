//! Images of simulation results, drawn without any graphics hardware.

mod canvas;
mod color;
mod font;
mod plot;
mod png;
mod text;
mod truetype;

pub use canvas::{Align, Canvas, Corner};
pub use color::{Color, Coloring, Map, Scale};
pub use plot::{
    Arrow, Curves, InnerFace, Look, MARK, Normals, Picture, Placement, SAMPLING, Scene, Series,
    Side, Style, Triangle, View, part_color, short, short_among,
};
pub use png::write_png;
pub use text::{Face, Fonts, Stencil, set_fonts, stencil, text_width};
pub use truetype::{TrueType, count as count_fonts};

/// A picture with rows from top to bottom.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Image {
    pub width: usize,
    pub height: usize,
    pub pixels: Vec<Color>,
}
