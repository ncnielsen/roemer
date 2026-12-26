# Divisions by constants as multiplications, on both sides (RW-25)

**NOT APPROVED. Ask the Author first (rule zero, `00_START_HERE.md`).** The patch is for a scratch copy, to measure the time on a real card.

`rw25_both_sides.patch` changes 31 lines: 15 of `gpu/src/z4c.cu`, one each of `gpu/src/fluid.cu` and `gpu/src/fluid_cells.cu`, 9 of `solver/src/spacetime/z4c.rs` and 5 of `solver/src/spacetime/z4c_grid.rs`.
`x / (12 h)`, `x / (12 h^2)`, `x / (144 h^2)` and `x / 3` become a multiplication by the reciprocal, formed the same way on both sides. The reciprocals are rounded once, so the last digits of every
result change (rounding error of a rate 3.72 instead of 3.66 units of the last digit of the field's size).

`result.txt`: ten tests of the emulated card with the patch on both sides, run with `tests.sh`. "Equal bits" means that card and processor still agree in every bit after the change. All ten do.
The golden digests are not among them: they hold the old bits and would have to be renewed with the Author's agreement.

**What the first try taught.** The first version changed `z4c.cu` and the Rust text only. Eight tests of vacuum passed; both tests of stars failed (518,975 of 2,133,475 values differed, by at most 2.3e-17), because the
fluid's two kernels hold their own copies of the same first difference (`fluid.cu:742`, `fluid_cells.cu:111`). The tests do their work; the copies are the reason for RW-5. `cosmology.cu` and `linear.cu` have
copies too, each with a partner of its own in the Rust text, and stay as they are here.

Counts of instructions: `../nv/`.
