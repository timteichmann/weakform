//! Operations on vectors.

use crate::level::{Level, level};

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
        pub fn $name($($argument: $kind),*) $(-> $result)? {
            #[cfg(target_arch = "x86_64")]
            {
                #[target_feature(enable = "avx2,fma")]
                fn wide($($argument: $kind),*) $(-> $result)? {
                    $body::<true>($($argument),*)
                }
                if level() >= Level::Avx2 {
                    // SAFETY: The processor has these instructions.
                    return unsafe { wide($($argument),*) };
                }
            }
            let _: Level = level();
            $body::<{ cfg!(target_arch = "aarch64") }>($($argument),*)
        }
    };
}

/// `a * b + c`, in a single instruction if there is one.
#[inline(always)]
fn multiply_add<const FUSED: bool>(a: f64, b: f64, c: f64) -> f64 {
    if FUSED { a.mul_add(b, c) } else { a * b + c }
}

const LANES: usize = 16;

#[inline(always)]
fn dot_of<const FUSED: bool>(a: &[f64], b: &[f64]) -> f64 {
    let count = a.len().min(b.len());
    let ((a_chunks, a_rest), (b_chunks, b_rest)) = (
        a[..count].as_chunks::<LANES>(),
        b[..count].as_chunks::<LANES>(),
    );
    let mut sums = [0.0; LANES];
    for (a, b) in a_chunks.iter().zip(b_chunks) {
        for i in 0..LANES {
            sums[i] = multiply_add::<FUSED>(a[i], b[i], sums[i]);
        }
    }
    let mut rest = 0.0;
    for (a, b) in a_rest.iter().zip(b_rest) {
        rest = multiply_add::<FUSED>(*a, *b, rest);
    }
    sums.iter().sum::<f64>() + rest
}

#[inline(always)]
fn add_scaled_of<const FUSED: bool>(target: &mut [f64], factor: f64, values: &[f64]) {
    for (t, value) in target.iter_mut().zip(values) {
        *t = multiply_add::<FUSED>(factor, *value, *t);
    }
}

#[inline(always)]
fn gather_dot_of<const FUSED: bool>(values: &[f64], places: &[u32], x: &[f64]) -> f64 {
    const LANES: usize = 4;
    let ((value_chunks, value_rest), (place_chunks, place_rest)) =
        (values.as_chunks::<LANES>(), places.as_chunks::<LANES>());
    let mut sums = [0.0; LANES];
    for (values, places) in value_chunks.iter().zip(place_chunks) {
        for i in 0..LANES {
            sums[i] = multiply_add::<FUSED>(values[i], x[places[i] as usize], sums[i]);
        }
    }
    let mut rest = 0.0;
    for (value, &place) in value_rest.iter().zip(place_rest) {
        rest = multiply_add::<FUSED>(*value, x[place as usize], rest);
    }
    sums.iter().sum::<f64>() + rest
}

for_all_levels! {
    /// The sum of the products of two vectors.
    dot, dot_of, (a: &[f64], b: &[f64]) -> f64
}
for_all_levels! {
    /// Adds a multiple of `values` to `target`.
    add_scaled, add_scaled_of, (target: &mut [f64], factor: f64, values: &[f64])
}
for_all_levels! {
    /// The sum of the products of `values` with those at the `places` in `x`.
    gather_dot, gather_dot_of, (values: &[f64], places: &[u32], x: &[f64]) -> f64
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
