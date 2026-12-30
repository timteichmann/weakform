use weakform_kernels::map;

use crate::block_ilu::invert;
use crate::{CsrMatrix, Preconditioner, ZeroPivot};

/// Solves equations for what is carried along by following it from block to block.
///
/// This suits discontinuous elements where a cell only depends on those that something comes
/// from. Then the blocks have an order in which each one can be solved exactly. Where they depend
/// on each other in a circle, one of the entries is left out, like all those between different
/// lines.
pub struct Sweep {
    size: usize,
    lines: Vec<Line>,
}

/// Blocks that are solved one after the other.
struct Line {
    unknowns: Vec<u32>,
    /// First unknown of each block, and the end of the last one.
    starts: Vec<u32>,
    /// The inverse of each block, one after the other.
    inverses: Vec<f64>,
    /// Range of the entries of each unknown.
    rows: Vec<u32>,
    /// Places in the line, all in earlier blocks.
    columns: Vec<u32>,
    values: Vec<f64>,
}

impl Sweep {
    /// Every unknown must be in one block of one line.
    pub fn new(matrix: &CsrMatrix, lines: &[Vec<Vec<u32>>]) -> Result<Self, ZeroPivot> {
        let count: usize = lines.iter().flatten().map(Vec::len).sum();
        assert_eq!(count, matrix.size(), "the lines must cover all unknowns");
        // The line and the block of each unknown.
        let mut places = vec![(0, 0); matrix.size()];
        for (line, blocks) in lines.iter().enumerate() {
            for (block, unknowns) in blocks.iter().enumerate() {
                for &unknown in unknowns {
                    places[unknown as usize] = (line as u32, block as u32);
                }
            }
        }
        let lines = map(lines.len(), |line| {
            Line::new(matrix, &lines[line], line as u32, &places)
        });
        Ok(Sweep {
            size: matrix.size(),
            lines: lines.into_iter().collect::<Result<_, _>>()?,
        })
    }
}

impl Preconditioner for Sweep {
    fn apply(&self, x: &mut [f64]) {
        assert_eq!(x.len(), self.size);
        let source = &*x;
        let solutions = map(self.lines.len(), |line| self.lines[line].solve(source));
        for (line, solution) in self.lines.iter().zip(solutions) {
            for (&unknown, value) in line.unknowns.iter().zip(solution) {
                x[unknown as usize] = value;
            }
        }
    }
}

/// The blocks in an order in which each one comes after those that it depends on.
fn sorted(sources: &[Vec<u32>]) -> Vec<usize> {
    let mut order = Vec::with_capacity(sources.len());
    let mut is_seen = vec![false; sources.len()];
    // Blocks whose sources are not all in the order yet, and how many of these were looked at.
    let mut open: Vec<(usize, usize)> = Vec::new();
    for first in 0..sources.len() {
        if std::mem::replace(&mut is_seen[first], true) {
            continue;
        }
        open.push((first, 0));
        while let Some((block, next)) = open.last_mut() {
            match sources[*block].get(*next) {
                Some(&source) => {
                    *next += 1;
                    if !std::mem::replace(&mut is_seen[source as usize], true) {
                        open.push((source as usize, 0));
                    }
                }
                None => {
                    order.push(*block);
                    open.pop();
                }
            }
        }
    }
    order
}

impl Line {
    fn new(
        matrix: &CsrMatrix,
        blocks: &[Vec<u32>],
        number: u32,
        places: &[(u32, u32)],
    ) -> Result<Self, ZeroPivot> {
        // Entries of a row in this line, with their blocks.
        let entries = |unknown: u32| {
            let (columns, values) = matrix.row(unknown as usize);
            let entries = columns
                .iter()
                .zip(values)
                .filter(|(_, value)| **value != 0.0);
            entries.filter_map(|(&column, &value)| {
                let (line, block) = places[column as usize];
                (line == number).then_some((column, block, value))
            })
        };
        let sources: Vec<Vec<u32>> = blocks
            .iter()
            .enumerate()
            .map(|(own, unknowns)| {
                let all = unknowns.iter().flat_map(|&unknown| entries(unknown));
                let others = all.map(|(_, block, _)| block);
                let mut others: Vec<u32> = others.filter(|&other| other != own as u32).collect();
                others.sort_unstable();
                others.dedup();
                others
            })
            .collect();
        let order = sorted(&sources);
        let mut line = Line {
            unknowns: Vec::new(),
            starts: vec![0],
            inverses: Vec::new(),
            rows: vec![0],
            columns: Vec::new(),
            values: Vec::new(),
        };
        // The place of the first unknown of each block that is already there.
        let mut known: Vec<Option<u32>> = vec![None; blocks.len()];
        for index in order {
            let block = &blocks[index];
            let first = line.inverses.len();
            line.inverses.resize(first + block.len() * block.len(), 0.0);
            for (row, &unknown) in block.iter().enumerate() {
                for (column, other, value) in entries(unknown) {
                    let place = || blocks[other as usize].iter().position(|&u| u == column);
                    if other as usize == index {
                        let place = place().expect("it is in the block");
                        line.inverses[first + row * block.len() + place] = value;
                    } else if let Some(start) = known[other as usize] {
                        let place = place().expect("it is in the block");
                        line.columns.push(start + place as u32);
                        line.values.push(value);
                    }
                }
                line.rows.push(line.columns.len() as u32);
            }
            let inverse = &mut line.inverses[first..];
            invert(inverse, block.len()).map_err(|row| ZeroPivot {
                row: block[row] as usize,
            })?;
            known[index] = Some(line.unknowns.len() as u32);
            line.unknowns.extend(block);
            line.starts.push(line.unknowns.len() as u32);
        }
        Ok(line)
    }

    fn solve(&self, source: &[f64]) -> Vec<f64> {
        let mut x: Vec<f64> = Vec::with_capacity(self.unknowns.len());
        let mut rest = Vec::new();
        let mut first = 0;
        for ends in self.starts.windows(2) {
            let [start, end] = [ends[0] as usize, ends[1] as usize];
            rest.clear();
            rest.extend((start..end).map(|place| {
                let entries = self.rows[place] as usize..self.rows[place + 1] as usize;
                let columns = self.columns[entries.clone()].iter();
                let products = columns.zip(&self.values[entries]);
                let known: f64 = products
                    .map(|(&column, value)| value * x[column as usize])
                    .sum();
                source[self.unknowns[place] as usize] - known
            }));
            let size = end - start;
            for row in self.inverses[first..first + size * size].chunks_exact(size) {
                x.push(row.iter().zip(&rest).map(|(a, b)| a * b).sum());
            }
            first += size * size;
        }
        x
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A matrix with room for all entries.
    fn dense(size: usize, entries: &[(usize, usize, f64)]) -> CsrMatrix {
        let starts = (0..=size).map(|row| row * size).collect();
        let columns = (0..size * size).map(|i| (i % size) as u32).collect();
        let mut matrix = CsrMatrix::from_pattern(starts, columns);
        for &(row, column, value) in entries {
            matrix.add(row, column, value);
        }
        matrix
    }

    /// Two lines of blocks of two, one forwards and one backwards. The solution is exact
    /// without the entries between them.
    #[test]
    fn chains_are_solved_in_their_direction() {
        let count = 40;
        let mut triplets = Vec::new();
        for block in 0..count {
            let is_forward = block < count / 2;
            let source = if is_forward {
                (block > 0).then(|| block - 1)
            } else {
                (block + 1 < count).then_some(block + 1)
            };
            for (i, j, value) in [(0, 0, 3.0), (0, 1, 1.0), (1, 0, -1.0), (1, 1, 2.0)] {
                triplets.push((2 * block + i, 2 * block + j, value));
                if let Some(source) = source {
                    triplets.push((2 * block + i, 2 * source + j, -0.7 * value + 0.1));
                }
            }
        }
        let matrix = dense(2 * count, &triplets);
        let block = |block: usize| vec![2 * block as u32, 2 * block as u32 + 1];
        let lines = [0..count / 2, count / 2..count];
        let lines = lines.map(|blocks| blocks.map(block).collect::<Vec<_>>());
        let sweep = Sweep::new(&matrix, &lines).unwrap();
        let expected: Vec<f64> = (0..2 * count).map(|i| (i as f64).sin()).collect();
        let mut x = vec![0.0; 2 * count];
        matrix.multiply(&expected, &mut x);
        sweep.apply(&mut x);
        for (x, expected) in x.iter().zip(&expected) {
            assert!((x - expected).abs() < 1e-10);
        }
    }

    #[test]
    fn circles_are_cut() {
        let triplets = [(0, 0, 2.0), (1, 1, 2.0), (0, 1, 1.0), (1, 0, 1.0)];
        let matrix = dense(2, &triplets);
        let sweep = Sweep::new(&matrix, &[vec![vec![0], vec![1]]]).unwrap();
        let mut x = [2.0, 2.0];
        sweep.apply(&mut x);
        // The first one that is solved does not see the other one.
        assert!(x == [1.0, 0.5] || x == [0.5, 1.0]);
    }
}
