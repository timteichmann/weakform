//! Operations on vectors.

use crate::level::{Level, level};
use crate::real::Real;

/// Runs a function that is compiled for the best instructions of the processor.
///
/// Its loops use wider vectors there. This only affects code that is inlined into the
/// closure, so functions that it calls should be small or marked `#[inline(always)]`.
#[inline]
pub fn vectorized<R>(work: impl FnOnce() -> R) -> R {
    #[cfg(target_arch = "x86_64")]
    {
        #[target_feature(enable = "avx2,fma")]
        fn wide<R>(work: impl FnOnce() -> R) -> R {
            work()
        }
        if level() >= Level::Avx2 {
            // SAFETY: The processor has these instructions.
            return unsafe { wide(work) };
        }
    }
    work()
}

/// Defines a function that is compiled for each level and chooses the fastest one.
macro_rules! for_all_levels {
    ($(#[$doc:meta])* $name:ident, $body:ident, ($($argument:ident: $kind:ty),*) $(-> $result:ty)?) => {
        $(#[$doc])*
        #[inline]
        pub fn $name<T: Real>($($argument: $kind),*) $(-> $result)? {
            #[cfg(target_arch = "x86_64")]
            {
                #[target_feature(enable = "avx2,fma")]
                fn wide<T: Real>($($argument: $kind),*) $(-> $result)? {
                    $body::<true, T>($($argument),*)
                }
                if level() >= Level::Avx2 {
                    // SAFETY: The processor has these instructions.
                    return unsafe { wide($($argument),*) };
                }
            }
            let _: Level = level();
            $body::<{ cfg!(target_arch = "aarch64") }, T>($($argument),*)
        }
    };
}

/// `a * b + c`, in a single instruction if there is one.
#[inline(always)]
fn multiply_add<const FUSED: bool, T: Real>(a: T, b: T, c: T) -> T {
    if FUSED { a.mul_add(b, c) } else { a * b + c }
}

const LANES: usize = 16;

#[inline(always)]
fn dot_of<const FUSED: bool, T: Real>(a: &[T], b: &[T]) -> T {
    let count = a.len().min(b.len());
    let ((a_chunks, a_rest), (b_chunks, b_rest)) = (
        a[..count].as_chunks::<LANES>(),
        b[..count].as_chunks::<LANES>(),
    );
    let mut sums = [T::ZERO; LANES];
    for (a, b) in a_chunks.iter().zip(b_chunks) {
        for i in 0..LANES {
            sums[i] = multiply_add::<FUSED, T>(a[i], b[i], sums[i]);
        }
    }
    let mut rest = T::ZERO;
    for (a, b) in a_rest.iter().zip(b_rest) {
        rest = multiply_add::<FUSED, T>(*a, *b, rest);
    }
    sums.into_iter().fold(rest, |sum, value| sum + value)
}

#[inline(always)]
fn add_scaled_of<const FUSED: bool, T: Real>(target: &mut [T], factor: T, values: &[T]) {
    for (t, value) in target.iter_mut().zip(values) {
        *t = multiply_add::<FUSED, T>(factor, *value, *t);
    }
}

#[inline(always)]
fn gather_dot_of<const FUSED: bool, T: Real>(values: &[T], places: &[u32], x: &[T]) -> T {
    const LANES: usize = 4;
    let ((value_chunks, value_rest), (place_chunks, place_rest)) =
        (values.as_chunks::<LANES>(), places.as_chunks::<LANES>());
    let mut sums = [T::ZERO; LANES];
    for (values, places) in value_chunks.iter().zip(place_chunks) {
        for i in 0..LANES {
            sums[i] = multiply_add::<FUSED, T>(values[i], x[places[i] as usize], sums[i]);
        }
    }
    let mut rest = T::ZERO;
    for (value, &place) in value_rest.iter().zip(place_rest) {
        rest = multiply_add::<FUSED, T>(*value, x[place as usize], rest);
    }
    sums.into_iter().fold(rest, |sum, value| sum + value)
}

for_all_levels! {
    /// The sum of the products of two vectors.
    dot, dot_of, (a: &[T], b: &[T]) -> T
}
for_all_levels! {
    /// Adds a multiple of `values` to `target`.
    add_scaled, add_scaled_of, (target: &mut [T], factor: T, values: &[T])
}
for_all_levels! {
    /// The sum of the products of `values` with those at the `places` in `x`.
    gather_dot, gather_dot_of, (values: &[T], places: &[u32], x: &[T]) -> T
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sums_match_the_definition() {
        for count in [0, 3, 16, 77] {
            let a: Vec<f64> = (0..count).map(|i| i as f64).collect();
            let expected = (0..count).map(|i| i * i).sum::<usize>() as f64;
            assert_eq!(dot(&a, &a), expected);
            let places: Vec<u32> = (0..count as u32).rev().collect();
            let reversed: Vec<f64> = a.iter().rev().copied().collect();
            assert_eq!(gather_dot(&reversed, &places, &a), expected);
            let mut target = a.clone();
            add_scaled(&mut target, 2.0, &a);
            assert_eq!(target, a.iter().map(|x| 3.0 * x).collect::<Vec<_>>());
        }
    }
}
