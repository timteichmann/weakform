//! The graphical interface.
//!
//! [`App`] turns events into pictures. It does not know the platform that shows them, so
//! everything can be tested without a window.
//!
//! All visible text is terse engineering language: labels, technical terms, values and units.
//! There are no sentences, explanations or instructions.

mod app;
mod catalog;
mod change;
mod completion;
mod controls;
mod couplings;
mod cutaway;
mod display;
mod drawing;
mod editor;
mod evaluations;
mod export;
mod fonts;
mod forms;
mod icons;
mod input;
mod library;
mod list;
mod messages;
mod needs;
mod outline;
mod paint;
mod picked;
mod places;
mod popup;
mod quantities;
mod references;
mod settings;
mod sketch;
mod sketcher;
mod start;
mod steady;
mod theme;
mod tree;
mod trouble;
mod tutorial;
mod view;
mod worker;

pub use app::App;
pub use controls::Pointer;
pub use fonts::load_fonts;
pub use input::{Button, Command, Decoration, Event, Key, Modifiers};
