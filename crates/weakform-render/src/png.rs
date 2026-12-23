//! The PNG file format.

use std::io::{self, Write};

use crate::Image;

/// Writes an image as a PNG file with compression.
pub fn write_png(writer: &mut dyn Write, image: &Image) -> io::Result<()> {
    writer.write_all(b"\x89PNG\r\n\x1a\n")?;
    let mut header = Vec::new();
    header.extend((image.width as u32).to_be_bytes());
    header.extend((image.height as u32).to_be_bytes());
    // Eight bits each for red, green and blue.
    header.extend([8, 2, 0, 0, 0]);
    write_chunk(writer, b"IHDR", &header)?;
    // Each row holds the differences to the row above, which compress well.
    let mut data = Vec::with_capacity(image.height * (3 * image.width + 1));
    let mut previous = vec![0; 3 * image.width];
    for row in image.pixels.chunks(image.width) {
        let bytes: Vec<u8> = row.iter().flatten().copied().collect();
        data.push(2);
        data.extend(bytes.iter().zip(&previous).map(|(a, b)| a.wrapping_sub(*b)));
        previous = bytes;
    }
    write_chunk(writer, b"IDAT", &compress(&data))?;
    write_chunk(writer, b"IEND", &[])
}

fn write_chunk(writer: &mut dyn Write, kind: &[u8; 4], data: &[u8]) -> io::Result<()> {
    writer.write_all(&(data.len() as u32).to_be_bytes())?;
    writer.write_all(kind)?;
    writer.write_all(data)?;
    let checksum = kind.iter().chain(data).fold(u32::MAX, |sum, &byte| {
        (0..8).fold(sum ^ u32::from(byte), |sum, _| {
            (sum >> 1) ^ (0xedb8_8320 * (sum & 1))
        })
    });
    writer.write_all(&(!checksum).to_be_bytes())
}

/// Bits, with the first one in the lowest position of each byte.
#[derive(Default)]
struct Bits {
    bytes: Vec<u8>,
    pending: u64,
    count: u32,
}

impl Bits {
    fn push(&mut self, value: u32, count: u32) {
        self.pending |= u64::from(value) << self.count;
        self.count += count;
        while self.count >= 8 {
            self.bytes.push(self.pending as u8);
            self.pending >>= 8;
            self.count -= 8;
        }
    }

    /// Adds a code whose first bit is the highest one.
    fn push_code(&mut self, code: u32, count: u32) {
        self.push(code.reverse_bits() >> (32 - count), count);
    }

    /// Adds a byte, the end mark or a length in the fixed code of the format.
    fn push_symbol(&mut self, symbol: u32) {
        match symbol {
            0..=143 => self.push_code(0x30 + symbol, 8),
            144..=255 => self.push_code(0x190 + symbol - 144, 9),
            256..=279 => self.push_code(symbol - 256, 7),
            _ => self.push_code(0xc0 + symbol - 280, 8),
        }
    }
}

/// Splits a number into the index of its class, and the position in the class.
///
/// Classes start at `first` and contain `2^extra` numbers, with `extra` growing
/// after every `per_size` classes.
fn class(value: u32, per_size: u32) -> (u32, u32, u32) {
    if value < 2 * per_size {
        return (value, 0, 0);
    }
    let extra = value.ilog2() - per_size.ilog2();
    let index = per_size * extra + (value >> extra);
    (index, value & ((1 << extra) - 1), extra)
}

/// Compresses data in the zlib format, replacing repetitions by references.
fn compress(data: &[u8]) -> Vec<u8> {
    const SHORTEST: usize = 3;
    const LONGEST: usize = 258;
    const REACH: usize = 32_768;
    let mut bits = Bits {
        bytes: vec![0x78, 0x01],
        ..Bits::default()
    };
    // A single block with the fixed code.
    bits.push(1, 1);
    bits.push(1, 2);
    // The latest position of each sequence of three bytes.
    let mut latest = vec![usize::MAX; 1 << 15];
    let hash = |at: usize| {
        let key = u32::from_le_bytes([data[at], data[at + 1], data[at + 2], 0]);
        (key.wrapping_mul(0x9e37_79b1) >> 17) as usize
    };
    let mut position = 0;
    while position < data.len() {
        let mut length = 0;
        let mut distance = 0;
        if position + SHORTEST <= data.len() {
            let candidate = std::mem::replace(&mut latest[hash(position)], position);
            if candidate != usize::MAX && position - candidate <= REACH {
                let limit = LONGEST.min(data.len() - position);
                length = (0..limit)
                    .take_while(|i| data[candidate + i] == data[position + i])
                    .count();
                distance = position - candidate;
            }
        }
        if length < SHORTEST {
            bits.push_symbol(u32::from(data[position]));
            position += 1;
            continue;
        }
        if length == LONGEST {
            bits.push_symbol(285);
        } else {
            let (index, rest, extra) = class((length - SHORTEST) as u32, 4);
            bits.push_symbol(257 + index);
            bits.push(rest, extra);
        }
        let (index, rest, extra) = class(distance as u32 - 1, 2);
        bits.push_code(index, 5);
        bits.push(rest, extra);
        for skipped in position + 1..(position + length).min(data.len().saturating_sub(2)) {
            latest[hash(skipped)] = skipped;
        }
        position += length;
    }
    bits.push_symbol(256);
    bits.push(0, 7);
    let (mut a, mut b) = (1_u32, 0_u32);
    for &byte in data {
        a = (a + u32::from(byte)) % 65_521;
        b = (b + a) % 65_521;
    }
    bits.bytes.extend((b << 16 | a).to_be_bytes());
    bits.bytes
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Reader<'a> {
        data: &'a [u8],
        position: usize,
    }

    impl Reader<'_> {
        fn bit(&mut self) -> u32 {
            let bit = self.data[self.position / 8] >> (self.position % 8) & 1;
            self.position += 1;
            u32::from(bit)
        }

        fn code(&mut self, start: u32, count: u32) -> u32 {
            (0..count).fold(start, |code, _| code << 1 | self.bit())
        }

        fn number(&mut self, index: u32, per_size: u32) -> u32 {
            let extra = (index / per_size).saturating_sub(1);
            let first = if extra == 0 {
                index
            } else {
                (per_size + index % per_size) << extra
            };
            (0..extra).fold(first, |sum, i| sum + (self.bit() << i))
        }
    }

    /// Decompresses what `compress` can produce.
    fn decompress(data: &[u8]) -> Vec<u8> {
        let mut reader = Reader { data, position: 16 };
        assert_eq!(reader.code(0, 3), 0b110);
        let mut result: Vec<u8> = Vec::new();
        loop {
            let code = reader.code(0, 7);
            let symbol = if code < 24 {
                256 + code
            } else {
                match reader.code(code, 1) {
                    code @ 0x30..=0xbf => code - 0x30,
                    code @ 0xc0..=0xc7 => 280 + code - 0xc0,
                    code => 144 + reader.code(code, 1) - 0x190,
                }
            };
            match symbol {
                0..=255 => result.push(symbol as u8),
                256 => return result,
                _ => {
                    let length = match symbol {
                        285 => 258,
                        _ => 3 + reader.number(symbol - 257, 4),
                    };
                    let index = reader.code(0, 5);
                    let distance = 1 + reader.number(index, 2) as usize;
                    for _ in 0..length {
                        result.push(result[result.len() - distance]);
                    }
                }
            }
        }
    }

    #[test]
    fn compression_keeps_the_data() {
        let mut state = 1_u32;
        let mut random = || {
            state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            state >> 24
        };
        let noise: Vec<u8> = (0..5000).map(|_| random() as u8).collect();
        let pattern: Vec<u8> = (0..100_000)
            .map(|i: u64| (i * i / 5000 % 251) as u8)
            .collect();
        for data in [
            vec![],
            vec![7],
            vec![0; 70_000],
            noise.clone(),
            pattern,
            noise.repeat(9),
        ] {
            let compressed = compress(&data);
            assert_eq!(decompress(&compressed), data);
        }
        assert!(compress(&vec![0; 70_000]).len() < 1000);
    }

    #[test]
    fn classes_follow_the_tables_of_the_format() {
        // Lengths 3, 10, 11, 12, 13, 257; distances 1, 4, 5, 7, 24577.
        assert_eq!(class(0, 4), (0, 0, 0));
        assert_eq!(class(7, 4), (7, 0, 0));
        assert_eq!(class(8, 4), (8, 0, 1));
        assert_eq!(class(9, 4), (8, 1, 1));
        assert_eq!(class(10, 4), (9, 0, 1));
        assert_eq!(class(254, 4), (27, 30, 5));
        assert_eq!(class(3, 2), (3, 0, 0));
        assert_eq!(class(4, 2), (4, 0, 1));
        assert_eq!(class(6, 2), (5, 0, 1));
        assert_eq!(class(24_576, 2), (29, 0, 13));
    }
}
