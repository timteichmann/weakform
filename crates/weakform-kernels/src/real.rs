//! Numbers with double or single precision.

use std::fmt::Debug;
use std::ops::{Add, AddAssign, Div, Mul, MulAssign, Neg, Sub, SubAssign};

use crate::product::Tiles;

/// `f64` or `f32`.
///
/// Numbers with single precision need half of the memory, and twice as many of them are
/// handled at once. They suit intermediate results that are corrected afterwards.
pub trait Real:
    Copy
    + Debug
    + Default
    + PartialOrd
    + Send
    + Sync
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
    + AddAssign
    + SubAssign
    + MulAssign
    + Tiles
    + 'static
{
    const ZERO: Self;
    const ONE: Self;
    /// The distance from one to the next number.
    const EPSILON: f64;

    /// The closest number.
    fn from_f64(value: f64) -> Self;
    fn to_f64(self) -> f64;
    fn abs(self) -> Self;
    fn copysign(self, sign: Self) -> Self;
    /// `self * factor + other` with a single rounding.
    fn mul_add(self, factor: Self, other: Self) -> Self;
}

macro_rules! implement_real {
    ($kind:ident) => {
        impl Real for $kind {
            const ZERO: Self = 0.0;
            const ONE: Self = 1.0;
            const EPSILON: f64 = $kind::EPSILON as f64;

            #[inline(always)]
            fn from_f64(value: f64) -> Self {
                value as $kind
            }

            #[inline(always)]
            fn to_f64(self) -> f64 {
                self as f64
            }

            #[inline(always)]
            fn abs(self) -> Self {
                $kind::abs(self)
            }

            #[inline(always)]
            fn copysign(self, sign: Self) -> Self {
                $kind::copysign(self, sign)
            }

            #[inline(always)]
            fn mul_add(self, factor: Self, other: Self) -> Self {
                $kind::mul_add(self, factor, other)
            }
        }
    };
}

implement_real!(f64);
implement_real!(f32);
