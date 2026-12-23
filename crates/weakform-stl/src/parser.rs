//! Reads the triangles of both variants of the format.

use weakform_geometry::vector::Point;

use crate::StlError;

/// Length of the header and of each triangle in binary files.
const HEADER: usize = 84;
const RECORD: usize = 50;

pub fn parse(data: &[u8]) -> Result<Vec<[Point; 3]>, StlError> {
    // Binary files may also start with "solid", but their length tells.
    let count = data
        .get(80..HEADER)
        .map(|bytes| u32::from_le_bytes(bytes.try_into().expect("four bytes")) as usize);
    if let Some(count) = count
        && count
            .checked_mul(RECORD)
            .and_then(|size| size.checked_add(HEADER))
            == Some(data.len())
    {
        return data[HEADER..]
            .as_chunks::<RECORD>()
            .0
            .iter()
            .map(read_record)
            .collect();
    }
    if data.trim_ascii_start().starts_with(b"solid") && !data.contains(&0) {
        return parse_text(data);
    }
    Err(StlError::Syntax(
        "it is neither a text nor a binary file of the right length".to_owned(),
    ))
}

fn read_record(record: &[u8; RECORD]) -> Result<[Point; 3], StlError> {
    let number = |index: usize| {
        let start = 12 + 4 * index;
        let bytes = record[start..start + 4].try_into().expect("four bytes");
        f64::from(f32::from_le_bytes(bytes))
    };
    let triangle: [Point; 3] =
        std::array::from_fn(|corner| std::array::from_fn(|axis| number(3 * corner + axis)));
    if triangle.iter().flatten().all(|x| x.is_finite()) {
        Ok(triangle)
    } else {
        Err(StlError::Syntax("a coordinate is not a number".to_owned()))
    }
}

fn parse_text(data: &[u8]) -> Result<Vec<[Point; 3]>, StlError> {
    let text = String::from_utf8_lossy(data);
    let mut triangles = Vec::new();
    let mut corners: Vec<Point> = Vec::new();
    for (index, line) in text.lines().enumerate() {
        let failed =
            |message: &str| Err(StlError::Syntax(format!("line {}: {message}", index + 1)));
        let mut words = line.split_ascii_whitespace();
        match words.next() {
            Some("vertex") => {
                let numbers: Vec<f64> = words.map_while(|word| word.parse().ok()).collect();
                match numbers[..] {
                    [x, y, z] if x.is_finite() && y.is_finite() && z.is_finite() => {
                        corners.push([x, y, z]);
                    }
                    _ => return failed("expected three coordinates"),
                }
            }
            Some("endfacet") => {
                let Ok(triangle) = <[Point; 3]>::try_from(std::mem::take(&mut corners)) else {
                    return failed("expected three corners before the end of the facet");
                };
                triangles.push(triangle);
            }
            _ => {}
        }
    }
    if corners.is_empty() {
        Ok(triangles)
    } else {
        Err(StlError::Syntax("the end is missing".to_owned()))
    }
}
