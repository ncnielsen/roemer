# 6. Performance

**Nothing here is approved. Ask the Author first (rule zero, `00_START_HERE.md`).**

All numbers are from one machine with 4 processor cores (x86-64 with AVX-512) that other jobs of this review used at the same time. Times are processor
time of the measuring thread, repeated several times, given as medians; ratios are safer than absolute numbers. **There was no graphics card.** What is
said about cards is read, not measured, and marked so.

## 6.1 The right-hand side of Z4c on the processor

One core, 226,981 points, 1+log slicing and Gamma driver, nanoseconds per point, 9 rounds in turn:

| Program (all give the library's bits) | smallest | median | largest |
|---|---|---|---|
| library, release profile | 2,532 | 2,591 | 4,000 |
| the same text compiled for AVX2 | 2,495 | 2,555 | 4,645 |
| recorded operations printed as C, no vectors | 947 | 959 | 1,268 |
| recorded, 4 lanes, today's memory order | 573 | 579 | 701 |
| recorded, 4 lanes, one array per field (Rust) | 438 | 450 | 518 |
| recorded, 8 lanes, one array per field | 365 | 379 | 430 |

Two things make the difference: operations that are written several times are done once (9,884 become 7,013 per point), and the vector lanes work on
neighbouring points at the same time. Neither happens by itself, whatever the compiler switches. With four threads the ratios stay (2.7, 5.5 and 6.3).
A second reviewer got there by another way: the function of the equations takes a tenth of a point's time, differencing the rest, and the unchanged operations on 4 points at a time are 2.3 to 3 times faster with the same bits (SPT-7).

## 6.2 Generalized harmonic and scalar Gauss-Bonnet on the processor

| Nanoseconds per point (median of 9) | as shipped | rearranged, same bits | ratio |
|---|---|---|---|
| right-hand side | 9,236 | 1,779 | 5.2 |
| of it, derivatives | 5,935 | 270 | 22 |
| radiative band, spread over all points | 1,227 | 151 | 8 |
| one Runge-Kutta step | 38,468 | 6,874 | 5.6 |
| scalar Gauss-Bonnet, right-hand side | 11,089 | about 6,200 | 1.8 |

The cost is the general index function that every stencil point goes through, with a branch for periodic grids and a division for mixed derivatives. The
dynamic call is less than a tenth.

The algebra at a point alone was also taken from one source (RW-5c): 906 ns today, 1,116 ns recorded without vectors, 381 ns with 4 lanes, 273 ns with 8. So for this system the recorded text gains only with
vectors; the first gain comes from the derivatives (the table above).

## 6.3 Serial work beside the parallel part

Read and partly measured; it limits the use of many threads (C-23 names the places):

- filling the band of a refined box from its parent is serial and computes the interpolation weights again for every field: 58 ms for a 33³ box of the
  generalized harmonic system, 14 ms when they are computed once per point, about a third of the box's right-hand side;
- the radiative band of that system is serial and visits all points;
- `roemer waves` takes a time that grows with the square of the rows (1,000 rows 0.4 s, 8,000 rows 14 s; 80,000 did not end in 10 minutes);
- the checksum of a checkpoint, written by hand, runs at 454 MB/s and reads each byte twice; the crate `crc32fast`, already among the dependencies, does 11.6 GB/s with the same value (RUNL-10);
- `Fluid3d` is serial and computes each face twice (C-32); box moves and the copies around a step are serial.

For the Z4c tree it was measured (MSH-5). Processor time of one thread, milliseconds:

| box | right-hand side | filling the band, as it is | the same bits, weights once per axis and all fields together | serial share of a step, 1 thread | on 4 threads (calculated) |
|---|---|---|---|---|---|
| 33³ | 53 | 48 | 4.0 | 47 % | 78 % |
| 81³ | 1,190 | 444 | 36 | 30 % | 63 % |

A whole coarse step on three levels of 33 points takes 5.07 s as it is and 2.99 s with the cheaper and parallel band fill, with identical bits after seven steps. On 4 threads the gain is 2.2 to 4.3
times by calculation.

**Where a whole run spends its time.** A small sampling profiler (`evidence/lead/profile/`) looked at the program's stacks every 2 ms of processor time while it computed two run files, shortened, on one worker thread (R1: the first 800 s, 400,000 samples; stars: 52,000 samples):

| Share of the samples | binary of black holes R1 (2.67 million points) | two neutron stars (7 levels) |
|---|---|---|
| in the parallel part | 65.9 % | 65.6 % |
| **serial, on the main thread** | **34.1 %** | **34.4 %** |
| filling the edges of refined boxes (`sphere::interpolate`, its roundings, `fill_band`) | 31 % | 25 % |
| second derivatives (`d2`) | 22.3 % | 12.6 % |
| the rest of the right-hand side of the spacetime | 42 % | 26 % |
| WENO-Z | | 7.1 % |
| checkpoints, waves, constraints and horizon together | 1.3 % | |

So more threads can make R1 at most 2.9 times faster than one thread: 2.0 times on 4 threads, 2.4 times on 8. With RW-15 the serial part falls from 34 to about 3 %. By this profile R1 then runs 1.4 times faster on one thread, 2.5 times on 4 and
3.6 times on 8 (calculated). The right-hand side comes next (RW-5a).

## 6.4 The card (instructions counted, times not measured)

No card was available. But NVIDIA's compiler runs without one, so the stage kernel (`z4c_rk4_interior`) was compiled for the RTX 4090 with the
project's own options and its machine instructions were counted. The compiled program of one grid point was then translated back into C and run with a
counter, because a count of the text alone counts loops once. It gives the library's bits (0 of 1,320 results differ), so it is the same program.

**Double-precision instructions executed per grid point and stage** (a division costs 8: the compiler makes 7 fused operations and 1 multiplication of it):

| Program | add | multiply | fused | divide | compare | together | loads |
|---|---|---|---|---|---|---|---|
| **the kernel as it is** (options of a vacuum run) | 2,972 | 2,605 | 0 | 269 | 72 | **7,801** | 1,490 |
| **the same kernel with 15 changed lines (RW-25)** | 2,972 | 2,828 | 0 | 49 | 72 | **6,264** | 1,490 |
| recorded from one source, the same bits (RW-5b) | 3,230 | 2,306 | 0 | 269 | 7 | 7,695 | 990 |
| and `x / c` as `x * (1/c)` where c is the same at every point (RW-25) | 3,230 | 2,595 | 0 | 49 | 7 | 6,224 | 990 |
| and one `1/y` where a value of the point divides more than once | 3,230 | 2,640 | 0 | 8 | 7 | 5,941 | 990 |
| and `a*b + c` as one fused operation (RW-26) | 1,539 | 1,017 | 1,690 | 8 | 7 | **4,317** | 990 |

**Why this number matters.** Consumer cards have few units for double precision. The RTX 4090 can start 256 such instructions per clock, the RTX 5090 340 (data sheets).
At 2.5 to 2.7 GHz the 7,801 instructions need at least 11.3 to 12.2 ns per point on the first and 8.5 to 9.2 ns on the second. The project measured 13.3 and 9.4 ns. A third card agrees: the RTX 3090 (164 units, 1.7 to 1.9 GHz) needs at least 25 to 28 ns, and the project measured 30.8.
So these cards spend about nine tenths of the time on exactly these instructions, and the time will follow their number:

| | instructions | stage kernel of the RTX 4090 | a merged coarse step of R1 |
|---|---|---|---|
| as it is (measured by the project) | 7,801 | 13.2 ns | 6.4 s |
| RW-25: 15 lines of the present kernel | 6,264 | about 10.6 ns | about 5.5 s |
| RW-25, RW-26 and one source | 4,317 | about 7.3 ns | about 4.3 s |

The first row is measured, the others are calculated, and they are upper limits of the gain. **An experiment of an hour decides it:** apply `evidence/lead/rw25/rw25_both_sides.patch`
in a scratch copy (divisions by `12 h`, `12 h²`, `144 h²` and `3` become multiplications; 17 lines of three kernels, 14 lines of Rust; with it ten tests of the emulated card, stars included, still agree with the processor in every bit)
and run the timing test GP4. If the time does not fall by about a fifth, this reasoning
is wrong and RW-26 is not worth a question.

**Accuracy and the processor.** Against a calculation with 80-bit numbers the rounding error of a rate is, in units of the last digit of the field's size: 3.66 as it is, 3.72 with RW-25,
3.33 with fused operations. On the processor (8 lanes, median) the time falls from 406 to 343 ns with RW-25; the later steps change nothing.

**A second kernel says the same.** The filling of a refined box's edge (`rf_fill_band`) executes 509 double-precision instructions per value. A group of 32 threads then needs at least 24.5 ns on the RTX 4090 (256 per clock, 2.6 GHz); the project measured 27.0 to 27.7 ns
(`plan_band_kernel.md`). This filling is 22.5 % of a merged coarse step of R1. Interpolating once per step of the parent and only combining at each stage needs 376 instead of 4,072 instructions per value and step of the parent, with the same bits
(tried, `evidence/lead/band/`). By calculation a coarse step becomes about 1.24 times faster (RW-15).

**A trap that goes away with the divisions.** The project found that a flat box needs 17.5 instead of 13.3 ns, because a division with a numerator of zero takes a slow path and the whole
group of 32 threads waits (`plan_multi_gpu.md`, steps 4s to 4u). Of the 269 divisions 220 are by numbers that are the same at every point.

**Data-centre cards are another case.** By the same count the kernel uses about a fifth of what an A100 can calculate, a tenth of an H100, 3 to 4 % of an MI300X. There arithmetic is not
the limit. What the compiled kernel shows instead: each point loads 1,490 numbers where 990 are different, and its 255 registers do not suffice (1,148 bytes stored to and 3,368 bytes
read from memory per thread for values that do not fit). **The recorded text is worse in the second respect** (about 8,000 bytes each way), because it keeps many more values alive. So on these cards the
generated kernel could be slower, and only a measurement on a real card can tell. That is why RW-5b keeps the hand-written kernel until then.

**The rest of a step** was improved by the project in 0.14 (`plan_band_kernel.md`): after that the stages take 75 % of a merged coarse step, the bands 22 %, copies 1 %. For a star on three levels the counts per kernel are in `evidence/lead/ptx/counts_star.txt`: the edges
of the boxes and the right-hand side of the spacetime lead there too, then the fluid's faces and the metric at the cells' corners, where 59 divisions per corner are nearly all by `12 h`.

How to repeat: `evidence/lead/nv/README.md`. Clock rates and unit counts are from data sheets, not measured.

## 6.5 The card's memory (calculated)

A run is possible or not by its memory, and the cards at hand have 24 GB. The project's formula (`solver/src/run/residency.rs`, tested against the emulated card) says what each box holds.
Repeating it gives the program's own 41.03 and 57.64 GB for `verification/neutron-star-merger/runs/bns_g2_45km_n96s.toml` (14.8 million points, 22.1 million after the stars' boxes merge). Then I left out,
one after the other, what nobody reads:

| Buffers in GB | at the start | after the merger |
|---|---|---|
| as it is | 41.0 | 57.6 |
| the stress-energy once per card, not in every copy of the spacetime (MEM-1) | 32.3 | 47.0 |
| and one set of work arrays for all boxes (the pool of `ram_expansion`, without moving any box to the host) | 24.5 | 38.8 |
| and of the parent's states only what the child's edge reads (C-31) | 17.0 | 31.7 |
| and flux registers only at the interface (C-31) | 14.1 | 27.8 |
| and the Runge-Kutta sum in place, without the copy of the stage | 13.6 | 26.0 |
| and the cells' metric computed again after the children's step, not kept for every level | 8.7 | **20.4** |
| and the work on cells in four slabs of a box | 6.8 | 13.5 |
| for comparison: the state alone (22 fields, 5 conserved, 5 primitives) | 3.8 | 5.6 |

Today this run does not fit on a card of 24 GB after the merger, even with every box streamed from the host (25.8 GB, and 1,160 GB copied in each direction per coarse step, says `roemer check`). With
everything down to the line of 20.4 GB it would fit without copying anything.

None of the steps changes an operation on a number that is kept, so results keep their bits. The price is one more evaluation of the cells' metric per box step (the step that ends at 20.4 GB), or more launches (the last step); that has to be measured. In
the design of 3.4 all this comes by itself: the list of operations says when a buffer is read for the last time, and the memory a run needs is the largest set of buffers alive at once, not a formula written a second time.

How to repeat: `evidence/lead/card_memory/`.

## 6.6 In what order to look for speed

1. RW-5a: the vector code for the processor. The largest gain for the smallest change, without a new result.
2. RW-15 and the other serial parts of 6.3. RW-15 is small, keeps every bit and can go first; after step 1 the serial parts dominate on many cores.
   Where memory and not time decides whether a run is possible: RW-14 (6.5).
3. RW-25: multiplications in place of divisions by constants. One hour on a real card shows whether the counting of 6.4 is right.
4. After that RW-5b and, if the Author reopens the decision, RW-26. **No recommendation of this review about the card's speed rests on a measured time**; they rest on counted instructions.

How to repeat the measurements: `evidence/README.md`.
