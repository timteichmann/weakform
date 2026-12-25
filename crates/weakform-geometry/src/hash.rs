//! Tables with keys that are numbers of vertices, edges and faces.
//!
//! Such keys need no protection against input that is chosen to collide, as the standard
//! tables have it. The order of the entries is also the same in each run.

use std::hash::{BuildHasherDefault, Hasher};

pub type HashMap<K, V> = std::collections::HashMap<K, V, BuildHasherDefault<Multiplier>>;
pub type HashSet<K> = std::collections::HashSet<K, BuildHasherDefault<Multiplier>>;

/// Multiplicative hashing.
#[derive(Clone, Copy, Default)]
pub struct Multiplier(u64);

impl Hasher for Multiplier {
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        let (words, rest) = bytes.as_chunks();
        for &word in words {
            self.write_u64(u64::from_le_bytes(word));
        }
        for &byte in rest {
            self.write_u64(u64::from(byte));
        }
    }

    #[inline]
    fn write_u64(&mut self, word: u64) {
        // The golden ratio as a fraction of the whole range, rounded to an odd number.
        const FACTOR: u64 = 0x9E37_79B9_7F4A_7C15;
        self.0 = (self.0.rotate_left(23) ^ word).wrapping_mul(FACTOR);
    }

    #[inline]
    fn write_usize(&mut self, word: usize) {
        self.write_u64(word as u64);
    }

    #[inline]
    fn finish(&self) -> u64 {
        // The tables use the lowest bits, but the highest ones are mixed best.
        self.0 ^ (self.0 >> 32)
    }
}

#[cfg(test)]
mod tests {
    use std::hash::{BuildHasher, BuildHasherDefault};

    use super::*;

    #[test]
    fn neighboring_keys_are_spread() {
        let build = BuildHasherDefault::<Multiplier>::default();
        let mut counts = vec![0; 1 << 12];
        for a in 0..64_usize {
            for b in 0..64_usize {
                counts[build.hash_one([a, a + b]) as usize % (1 << 12)] += 1;
            }
        }
        // With as many places as keys, random numbers would meet about seven times at most.
        assert!(counts.iter().all(|&count| count <= 10));
        assert!(counts.iter().filter(|&&count| count == 0).count() < 2000);
    }
}
