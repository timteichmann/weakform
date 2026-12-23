use weakform_geometry::vector::{Point, distance};

/// The desired length of mesh edges at each point.
///
/// Small elements needed in one place grow gradually with the distance from it.
pub(crate) struct SizeField {
    pub maximum: f64,
    /// Growth of the size per unit of distance.
    pub growth: f64,
    /// Places with a smaller size.
    pub sources: Vec<(Point, f64)>,
}

impl SizeField {
    pub fn at(&self, point: Point) -> f64 {
        self.sources
            .iter()
            .map(|&(source, size)| size + self.growth * distance(source, point))
            .fold(self.maximum, f64::min)
    }
}

/// A reproducible pseudorandom number between -0.5 and 0.5.
pub(crate) fn noise(index: usize) -> f64 {
    let mut x = (index as u64)
        .wrapping_add(1)
        .wrapping_mul(0x9E37_79B9_7F4A_7C15);
    x = (x ^ (x >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    x ^= x >> 31;
    x as f64 / u64::MAX as f64 - 0.5
}
