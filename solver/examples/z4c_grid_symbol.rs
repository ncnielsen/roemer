//! Short waves on the evolution's grid: the frequencies ω(k) and dampings of the linearised semi-discrete system, taken from the
//! program's own right-hand side ([`Z4cGrid::rhs`] on a small periodic box, one field at one point displaced at a time).
//! Writes the 22 × 22 blocks of the stencil, one line per (offset, row, column, value); `short_waves/symbol.py` in
//! `verification/orbiting-binary` turns them into eigenvalues. Usage: `z4c_grid_symbol EPS OUT` (h = 1, flat space).
use numerical_relativity::spacetime::z4c::{Z4cParams, Z4C_FIELDS as F};
use numerical_relativity::spacetime::z4c_grid::Z4cGrid;
use std::io::Write;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let eps: f64 = a[1].parse().expect("EPS");
    const N: usize = 8; // stencils reach three points, so offsets −3..4 do not wrap onto each other
    let mut g = Z4cGrid::new_box([N; 3], 1.0);
    g.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
    let flat = g.raw().to_vec();
    let mut out = std::io::BufWriter::new(std::fs::File::create(&a[2]).expect("OUT"));
    let d = 1e-6;
    let j0 = g.index(4, 4, 4); // start of the point's fields
    for c in 0..F {
        let mut side = |s: f64| {
            g.raw_mut().copy_from_slice(&flat);
            g.raw_mut()[j0 + c] += s;
            g.rhs(&Z4cParams::default(), eps)
        };
        let (p, m) = (side(d), side(-d));
        for ix in 0..N {
            for iy in 0..N {
                for iz in 0..N {
                    let b = g.index(ix, iy, iz);
                    for r in 0..F {
                        let v = (p[b + r] - m[b + r]) / (2.0 * d);
                        if v.abs() > 1e-9 {
                            writeln!(out, "{} {} {} {r} {c} {v:.12e}", ix as i64 - 4, iy as i64 - 4, iz as i64 - 4).expect("write");
                        }
                    }
                }
            }
        }
    }
}
