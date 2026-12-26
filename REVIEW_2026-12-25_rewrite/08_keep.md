# 8. What is right, and what a rewrite must not lose

A rewrite loses things that nobody thought of writing down. This list names what was checked and found right, and the
properties of today's code that are worth more than its structure. **Before you remove or replace code, look here first, and ask the
Author (rule zero, `00_START_HERE.md`).**

## 8.1 Equations and formulas that were checked independently

"Independent" means: computed by another program that was written for this review from the published or physical equations and
shares nothing with the solver.

| System | Independent program | Points | Largest relative difference |
|---|---|---|---|
| Z4c, CCZ4, Z4cc, BSSN | physical equations with exact derivatives of random polynomials, changed to the code's variables by the chain rule | 8,064 cases | 4e-13 |
| Generalized harmonic | own geometry from random metrics and their second derivatives; the result must satisfy Einstein's equations plus the damping terms | 400 | 1.4e-15 |
| Scalar Gauss-Bonnet | own field equations from the variation of the action, sign and factor fixed by the Bianchi identity | 400 | 3.6e-15 (tensor), 2.5e-15 (scalar) |
| Relativistic fluid (Valencia form) | fluxes, sources, speeds, stress-energy | 2,000 | 2.3e-13 |
| Radiation fluid, gravitational-wave spectrum (cosmology) | own stress-energy; own polarisation sums | 262,440 modes | 1.1e-14; 9e-16 per bin |
| Bowen-York curvature | closed formula; linear and angular momentum on spheres | 200 | 4.1e-16 |

Also checked:

- The Gauss-Bonnet scalar on Kerr against its closed formula for spins 0 to 0.99: 8e-15.
- Characteristic speeds of the modified harmonic gauge: 3 + 4 + 4 on the three cones, eigenvectors complete.
- All constants and inequalities of the ten checks' judge agree with the written plan; the stored judgements of the soft checks, the magnetised star and the
  blind checks were reproduced from the stored files.
- **The Z4c kernel does the operations of the Rust text, for all numbers and all options.** Both were run on a number type that remembers how each result was made: all 768
  combinations of the options, each with 27 patterns of the shift's signs and χ above or not above zero; 912,384 of 912,384 results agree. The point kernel of the
  generalized harmonic system: 24 of 24.
- `fluid.cu` read line by line beside its Rust twin: the same operations except KRN-2 and KRN-3.
- The arithmetic of the multi-card trees: 1,731 of 1,731 random trees on 1 to 8 emulated cards equal the processor's values in every bit after every coarse step, the time histories and the places of the boxes included.
- **Stop and resume give the bits of the straight run**: flat box, black holes on two and three levels with all observers, a followed hole, a star on one level, a magnetised star on two levels with every option
  of the fluid and with tracers, a boson star, a cosmological run, three kinds of generalized harmonic run. Also after 15 kills at random moments, three of them while a checkpoint was being written, and after a full disk.
- A changed run file is refused at a resume, by the name of the key: 243 changes of one key each were all noticed. Of 130 wrong run files most are refused with a message that names the mistake (the rest: RUNL-7, RUNL-8).
- **The spectral solver for one and two holes** agrees with an independent axisymmetric solver in all 11 digits for spins of 0.5, 1 and 5, and in 8 digits for a boost; it converged in every hard case that was tried
  (separations 0.2 to 200, mass ratio 100, any axis). The extrinsic curvature of the punctures equals an independent formula to 4e-16.
- **The structure of a star in equilibrium** (mass, rest mass, lapse, conformal factor) agrees with an independent integration to 8 or 9 digits for seven stars, stable and unstable.
- The readers of LORENE and FUKA files: 201 cut files, absurd counts, the wrong byte order, wrong units and NaN are all refused, without a panic.
- The memory that `roemer check` foretells for a tree of black holes on a card: 204.1 MB foretold and 204.1 MB held, by the emulated card.
- **NVIDIA's compiler keeps the arithmetic.** The project's emulated tests of the Z4c stage kernel and of a coupled star on three levels were run with the kernels as that compiler made them: every bit is the processor's (`evidence/lead/ptx/`).
- **An error of the card is not swallowed**: 304 injected errors in six kinds of run were all passed on (one of them as a panic, GPH-3). The address checker found nothing in 5 runs, merging stars included. The memory foretold for a star tree, 155.7 MB, is what it held.
- **The magnetised fluid in a curved metric**: conserved variables, fluxes, sources and stress-energy against a calculation from the four-dimensional metric and the dual field tensor, 3,000 random cases, 4e-11; the simplified fast speed is never below the exact one in them;
  the staggered scheme with lapse, shift and curvature converges at order 2.0 in all nine rates. The recovery finds the right state in all 168,000 cases with magnetic pressures up to 1e10 times the gas pressure.
- **From the metric to the published waves**: an exact outgoing wave with all m of l = 2 and 3 gives modes, energy (1.6e-5), angular momentum (2.0e-5) and momentum (4e-5) with the right signs; the same wave on a grid converges at order 4.05 to 4.30.
- **Mass and spin of a tilted Kerr hole**, four directions and a = 0.6 and 0.9: mass to 1e-6, spin to 3e-6, direction to 0.0001 degrees. Nothing depends on the axes of the grid.
- **Scalar, complex scalar, Maxwell and Proca fields**: every right-hand side and stress-energy against their four-dimensional definitions in six random spacetimes, 4e-16.

## 8.2 Properties to keep, whatever the structure

| Property | Why it is worth its price |
|---|---|
| The card gives the processor's results bit for bit | it turns every comparison into yes or no, and makes the emulator a real test |
| Results do not depend on the number of threads, cards or computers, or on a stop and resume | a run can be repeated and continued anywhere; defects show at once |
| Golden digests change only with the Author's agreement | nothing changes by accident; this is what makes a rewrite in steps possible at all |
| `drive()`: one run loop over a system, its controllers and its observers, in an order that is written down | the best piece of structure in the run layer; extend it, do not replace it |
| Checkpoints: sections with checksums, a temporary file that is synced and then renamed, the previous file kept | see also RUNL-1, RUNL-2 and RUNL-11 for the gaps |
| The identity of a run: a resume with a changed run file is refused, a branch records where it comes from | prevents silent mixtures |
| `roemer check`: memory, time step, boxes, wrong names ("did you mean") before the run starts | users find mistakes in a second instead of a day |
| Errors that say what to do | the messages of the mesh and run layer are unusually good |
| Marks fixed and committed before a run, failed checks published | rare and valuable; the judges must become as strict as the habit (RW-4) |
| The emulator of a card | the card's code can be tested anywhere |
| Statements about limits in the guide | users are told what is not validated |

## 8.3 Pieces to carry over as they are

- `solver/src/spacetime/gh/equations.rs`, `solver/src/spacetime/sgb/equations.rs`, the right-hand sides in `solver/src/spacetime/z4c.rs`:
  move them into generic functions, do not write them again.
- Excision by copying rates outward, with the shift term and a copy reach of 3: steady to 100 M for spin 0 and 0.7 when the outer band is right.
- `solver/src/initial_data/two_punctures.rs`: the spectral solver agrees with the analytic limits of small spin and small momentum (0.39987 for 2/5,
  0.62492 for 5/8) and its error falls exponentially with the number of modes.
- `gpu/src/multi/`: the plan per level, the exchange of buffers instead of copies, only the needed part of the parent on each card, and the link
  between two computers. 1,731 random trees of black holes and Maxwell fields, cut at random places over 1 to 8 emulated cards, with moves, merges, regrids and rebuilds, gave the processor's bits in every case;
  150 connections cut at a random byte ended within seconds on both sides, none with a wrong number. One owner per value, everything else a copy: that is the whole proof of equal bits. (Stars and the periodic box were read, not run with random cuts.)
- `verification/blind-checks-0.15/test_judge.py`: a judge that is itself tested (4,163 cases, none wrong). The model for RW-4.
- The coupling of the horizon finder, the wave extraction and the characteristic extraction to analytic tests.

## 8.4 Things that look wrong and are not

A receiving assistant will stumble over these. They were checked; leave them alone unless the Author wants a change.

- Z4c damps Z at twice the rate of CCZ4 for the same `kappa1`. This is the published form of the conformal Z4c equations.
- κ₃ of CCZ4 is fixed at 1 (the fully covariant system). It is not documented, but it is right.
- The stage values of the fluid's older bits are preserved by comments that look like superstition ("this order keeps the bits"). They are needed as long as the
  digests are.
- The Weyl scalar has the sign Ψ₄ = −ḧ in both the grid's extraction and the characteristic extraction. What differs is the strain that is made from it (ANA-1).
