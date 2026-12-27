//! Which vector instructions the processor has.

use std::sync::OnceLock;

/// Sets of instructions, from the slowest to the fastest.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Level {
    /// What every processor of the architecture has.
    Portable,
    /// Four numbers with double precision at once on x86.
    #[cfg(target_arch = "x86_64")]
    Avx2,
    /// Eight of them at once on x86.
    #[cfg(target_arch = "x86_64")]
    Avx512,
}

pub(crate) fn level() -> Level {
    static LEVEL: OnceLock<Level> = OnceLock::new();
    *LEVEL.get_or_init(detect)
}

#[cfg(target_arch = "x86_64")]
fn detect() -> Level {
    if !is_x86_feature_detected!("avx2") || !is_x86_feature_detected!("fma") {
        Level::Portable
    } else if is_x86_feature_detected!("avx512f") {
        Level::Avx512
    } else {
        Level::Avx2
    }
}

#[cfg(not(target_arch = "x86_64"))]
fn detect() -> Level {
    Level::Portable
}

/// All levels that this processor supports.
#[cfg(test)]
pub(crate) fn supported() -> Vec<Level> {
    #[cfg(target_arch = "x86_64")]
    let all = [Level::Portable, Level::Avx2, Level::Avx512];
    #[cfg(not(target_arch = "x86_64"))]
    let all = [Level::Portable];
    all.into_iter().filter(|&other| other <= level()).collect()
}
