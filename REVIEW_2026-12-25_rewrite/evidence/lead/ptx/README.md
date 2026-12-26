# The card's compiled kernels, run on a processor

NVIDIA's compiler (NVRTC, from the Python package `nvidia-cuda-nvrtc-cu12`) runs without a card and turns a kernel into PTX, the card's portable machine
language. `ptxc.py` turns that PTX into C, one statement per instruction, with PTX's meaning (rounding, NaN, clamped shifts and conversions) and with
counters. `gxx.py` stands in for the compiler that the project's emulated card calls (`gpu/src/emulate.rs` starts a program named `g++`): it sends the kernel
through NVIDIA's compiler and `ptxc.py` first and hands the result to the real compiler. So the project's own tests of the emulated card run with what
NVIDIA's compiler made, not with what a processor's compiler made from the same text.

What this shows and the emulation alone cannot: whether the device compiler keeps the order of the operations and adds no fused ones.
What it does not show: the last step from PTX to the card's own instructions (made by the driver), the card's mathematical functions, races between threads.

| Test of the project (features `emulate`) | values compared | differ |
|---|---|---|
| `z4c_tests::gpu_fused_rk4_matches_unfused_and_cpu` | 437,500 per step, all formulations and matter models of that test | 0 |
| `fluid_tree::tests::gpu_refined_tov_matches_cpu`, coupled to the spacetime (twice) | 2,133,475 | 0 |
| the same, fixed spacetime | 1,445,975 | 0 |

Time: 75 s and 208 s, compiling included.

## Use

1. Build the project's GPU tests with `--features emulate --no-run`.
2. Put `gxx.py` as `g++` into a folder of its own, make it executable, put the folder first in `PATH`; set the paths at its head.
3. `run.sh TEST-PROGRAM TEST-NAME [FILE FOR THE COUNTS]`, then `table.py COUNTS [FIRST LAST]`.

`counts_z4c.txt`, `counts_star.txt`: per kernel the launches, threads, double-precision additions, multiplications, divisions, roots, comparisons, fused
operations, loads and stores (global, local), whole-number operations and branches.
