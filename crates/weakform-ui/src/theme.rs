//! Colors of the interface.

use weakform_render::Color;

#[derive(Debug)]
pub struct Theme {
    /// Behind all panels
    pub ground: Color,
    pub panel: Color,
    /// Fields, lists and pictures
    pub surface: Color,
    pub edge: Color,
    pub hover: Color,
    /// The chosen one of several choices
    pub raised: Color,
    pub selected: Color,
    pub ink: Color,
    /// Less important text
    pub soft: Color,
    /// Hints, and what cannot be used now
    pub faint: Color,
    pub accent: Color,
    pub accent_hover: Color,
    pub accent_pressed: Color,
    /// Text on the accent
    pub on_accent: Color,
    pub error: Color,
    pub error_surface: Color,
    pub good: Color,
    pub good_surface: Color,
    pub section: Color,
    pub comment: Color,
    /// Colors of the signs for shapes, materials, physics and results
    pub kinds: [Color; 4],
    /// How dark shadows are, from 0 to 1.
    pub shadow: f64,
}

pub static LIGHT: Theme = Theme {
    ground: [0xe9, 0xec, 0xf1],
    panel: [0xfb, 0xfc, 0xfd],
    surface: [0xff, 0xff, 0xff],
    edge: [0xdc, 0xe0, 0xe7],
    hover: [0xee, 0xf1, 0xf6],
    raised: [0xff, 0xff, 0xff],
    selected: [0xdf, 0xe9, 0xff],
    ink: [0x15, 0x1a, 0x23],
    soft: [0x55, 0x5f, 0x6e],
    faint: [0x8b, 0x94, 0xa2],
    accent: [0x25, 0x63, 0xeb],
    accent_hover: [0x3b, 0x76, 0xf6],
    accent_pressed: [0x1d, 0x4e, 0xc4],
    on_accent: [0xff, 0xff, 0xff],
    error: [0xc5, 0x2a, 0x32],
    error_surface: [0xfd, 0xea, 0xea],
    good: [0x0b, 0x7a, 0x55],
    good_surface: [0xdf, 0xf5, 0xec],
    section: [0x8a, 0x3f, 0xb8],
    comment: [0x5f, 0x7d, 0x6c],
    kinds: [
        [0x25, 0x63, 0xeb],
        [0xb7, 0x6e, 0x00],
        [0xc2, 0x41, 0x6c],
        [0x0b, 0x7a, 0x55],
    ],
    shadow: 0.16,
};

pub static DARK: Theme = Theme {
    ground: [0x0e, 0x11, 0x15],
    panel: [0x17, 0x1b, 0x21],
    surface: [0x1d, 0x22, 0x2a],
    edge: [0x2b, 0x32, 0x3d],
    hover: [0x25, 0x2c, 0x36],
    raised: [0x3a, 0x43, 0x51],
    selected: [0x20, 0x35, 0x5c],
    ink: [0xe7, 0xeb, 0xf1],
    soft: [0xa6, 0xb0, 0xbe],
    faint: [0x72, 0x7d, 0x8c],
    accent: [0x3f, 0x7c, 0xf5],
    accent_hover: [0x5a, 0x91, 0xff],
    accent_pressed: [0x2f, 0x66, 0xd8],
    on_accent: [0xff, 0xff, 0xff],
    error: [0xff, 0x8a, 0x8a],
    error_surface: [0x3d, 0x1f, 0x24],
    good: [0x4f, 0xd1, 0xa1],
    good_surface: [0x17, 0x35, 0x2c],
    section: [0xc9, 0x92, 0xee],
    comment: [0x82, 0xa3, 0x90],
    kinds: [
        [0x6b, 0xa1, 0xff],
        [0xe8, 0xa8, 0x3e],
        [0xf0, 0x7f, 0xa6],
        [0x4f, 0xd1, 0xa1],
    ],
    shadow: 0.32,
};

/// The middle of two colors.
pub fn between(a: Color, b: Color) -> Color {
    [0, 1, 2].map(|i| a[i].midpoint(b[i]))
}

/// Mostly the second color, for the ground of a sign with the first one.
pub fn faded(color: Color, ground: Color) -> Color {
    between(between(between(color, ground), ground), ground)
}
