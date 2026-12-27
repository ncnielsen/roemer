//! The grid points near places: those that the interpolation to the places reads ([`super::sphere::interpolate`]). A quantity wanted on
//! a sphere is computed there and nowhere else in the box.

use super::sphere::{axis_stencil, OutsideGrid, STENCIL};
use std::ops::Range;

/// Some points of a cube with `n` points along each axis: for every column (x, y) runs along z, in order, that do not touch.
pub(crate) struct Near {
    n: usize,
    /// Where each column's runs begin in `runs`, and the end of the last.
    first: Vec<u32>,
    runs: Vec<[u32; 2]>,
}

impl Near {
    /// The points that the interpolation to `places` reads, each once.
    pub(crate) fn places(places: impl IntoIterator<Item = [f64; 3]>, n: usize, h: f64) -> Result<Self, OutsideGrid> {
        let mut pieces: Vec<[u32; 2]> = Vec::new();
        for p in places {
            let [x, y, z] = p.map(|x| axis_stencil(x, n, h).map(|s| s.0));
            let (Some(x), Some(y), Some(z)) = (x, y, z) else { return Err(OutsideGrid { point: p }) };
            pieces.extend((0..STENCIL * STENCIL).map(|k| [((x + k / STENCIL) * n + y + k % STENCIL) as u32, z as u32]));
        }
        pieces.sort_unstable();
        pieces.dedup();
        let (mut first, mut runs) = (vec![0u32; n * n + 1], Vec::<[u32; 2]>::new());
        let mut last = u32::MAX;
        for [column, z] in pieces {
            let end = z + STENCIL as u32;
            match runs.last_mut() {
                Some(run) if last == column && z <= run[1] => run[1] = end,
                _ => {
                    runs.push([z, end]);
                    first[column as usize + 1] += 1;
                }
            }
            last = column;
        }
        for c in 0..n * n {
            first[c + 1] += first[c];
        }
        Ok(Self { n, first, runs })
    }

    /// The points with every index in `range`.
    pub(crate) fn cube(n: usize, range: Range<usize>) -> Self {
        let (mut first, mut runs) = (vec![0], Vec::new());
        for c in 0..n * n {
            if !range.is_empty() && range.contains(&(c / n)) && range.contains(&(c % n)) {
                runs.push([range.start as u32, range.end as u32]);
            }
            first.push(runs.len() as u32);
        }
        Self { n, first, runs }
    }

    /// Points along each axis of the cube.
    pub(crate) fn n(&self) -> usize {
        self.n
    }

    /// The runs of the column (`ix`, `iy`), cut to `inside`.
    pub(crate) fn column(&self, ix: usize, iy: usize, inside: &Range<usize>) -> impl Iterator<Item = Range<usize>> + '_ {
        let c = ix * self.n + iy;
        let (lo, hi) = (inside.start, inside.end);
        self.runs[self.first[c] as usize..self.first[c + 1] as usize].iter().map(move |r| (r[0] as usize).max(lo)..(r[1] as usize).min(hi)).filter(|r| !r.is_empty())
    }

    /// `f(ix, iy, iz)`, `C` numbers, at these points where every index is in `inside`, and zero at all others: as many numbers for every point of
    /// the cube, for [`super::sphere::interpolate`].
    pub(crate) fn values<const C: usize>(&self, inside: Range<usize>, f: impl Fn(usize, usize, usize) -> [f64; C] + Sync) -> Vec<f64> {
        use rayon::prelude::*;
        let n = self.n;
        let mut out = vec![0.0; n * n * n * C];
        out.par_chunks_mut(n * n * C).enumerate().filter(|(ix, _)| inside.contains(ix)).for_each(|(ix, plane)| {
            for iy in inside.clone() {
                for iz in self.column(ix, iy, &inside).flatten() {
                    plane[(iy * n + iz) * C..][..C].copy_from_slice(&f(ix, iy, iz));
                }
            }
        });
        out
    }
}
