# The balance of the star at rest: results

25 December 2026. Criteria: [PLAN.md](PLAN.md), committed before the code; one change of the data is noted there. On the processor only.

**In short, for the Author.**
- *Do the two options explain the difference between the codes?* **Yes.** With both switched on, Roemer's own step gives the other code's step: at most 7 % of the difference is left.
- *Are they better?* **Not by themselves.** The finer average helps only together with a better reconstruction (WENO-Z or MP5): then the false force on a star at rest is 2.4 times smaller. With our default, MC, it does nothing useful. The thin gas's pressure makes no difference that we can see.
- **The larger find:** with MC the false force is 40 times that of WENO-Z. That comes from MC itself, which flattens the density where it is largest.

**Advice: change neither default.** The question worth a long run is WENO-Z against MC, not these options.

## The checks

| | Check | Result |
|---|---|---|
| 1 | off means off | **met**: all 568 tests of the library passed (52 slow ones not run), and every stored record is equal to the last bit: the fluid's options, 22 whole runs, both identities, the old files |
| 2 | refusals | met: a card, several cards and a magnetic field refuse both options by name when the run file is read. *The refusals inside the card's own code are compiled, not run: no card was used* |
| 3 | the other code's step | **met** in all four steps |
| 4 | order of the balance | second order with WENO-Z and MP5; **unsettled by our rule** with MC and PPM (1.5) |
| 5 | a shock in a curved metric | met, narrowly: at most 1.094 times the error (limit 1.1), and larger in **every** case |
| 6 | the fluid's own tests with an option on | no failure in the physics; four tests fail with four points and two with K ρ², [listed below](#6-the-fluids-own-tests-with-an-option-on) |
| 7 | the star, briefly | no gain with MC, a small one in the speed with WENO-Z |

### 3. The other code's step
What is left of the difference, root mean square; the largest of the four steps ([one_step.txt](one_step.txt)):

| Option in Roemer | inside: D | S | τ | surface: D | S | τ |
|---|---|---|---|---|---|---|
| four points | 2.7 % | 0.0 % | 0.7 % | 100.2 % | 4.1 % | 13.7 % |
| K ρ² | 100 % | 100 % | 100 % | 7.3 % | 99.6 % | 100 % |
| **both** | **0.7 %** | **0.0 %** | **0.7 %** | **7.0 %** | **0.3 %** | **0.8 %** |

The first pair of runs (Γ = 2.00001 in both) gives the same table to 0.2 of a per cent. So the two leads of the trace are now shown in Roemer itself. The 5 to 7 % of D at the surface are open; the velocity is reconstructed in another form there.

### 4. The force left on the star at rest
Root mean square over r < 6.5 ([balance.txt](balance.txt)):

| | h = 0.5 | 0.25 | 0.125 | order | four points / two |
|---|---|---|---|---|---|
| MC | 2.08·10⁻⁶ | 7.53·10⁻⁷ | 2.68·10⁻⁷ | 1.49 | 1.00 |
| PPM | 2.28·10⁻⁶ | 8.18·10⁻⁷ | 2.90·10⁻⁷ | 1.49 | 1.00 |
| WENO-Z | 4.97·10⁻⁸ | 1.29·10⁻⁸ | 3.27·10⁻⁹ | 1.98 | **0.41 to 0.43** |
| MP5 | 4.96·10⁻⁸ | 1.29·10⁻⁸ | 3.27·10⁻⁹ | 1.98 | **0.41 to 0.43** |

As predicted, four points change the size and not the order.
*Added after the first look:* MC and PPM flatten the density where it is largest along an axis, in the cells next to the star's three middle planes. A first-order error in a layer one cell thick gives order 1.5. One unit away from those planes MC is of order 1.98 too, and there four points are **16 % worse** (PPM: 2.3 times better).

### 6. The fluid's own tests with an option on
Each option was made the default in a copy that is not committed. Of 234 tests of the library, 230 pass with four points and 232 with K ρ². The 12 tests of convergence and of the shock tube pass with both. 23 slow tests of the library and 3 of convergence were not run.

| Option | Test that fails | Why |
|---|---|---|
| four points | `a_zero_field_is_the_hydrodynamics_bit_for_bit` | exact bits: the magnetic path has the mean only; the numbers differ in the last digit |
| four points | `a_fuka_run_equals_superposed_table_stars` | exact bits: a stored digest. The comparison of the two runs in the same test holds, 2.7·10⁻¹³ |
| four points | `the_canonical_text_of_a_star` | the text now names the option |
| K ρ² | `the_rest_mass_budget_closes` | the budget closes, to 3·10⁻¹⁴. The test also asks that moving a box changes the mass at all. That change is rounding, about 10⁻¹⁵, and in one of four cases it is exactly 0 |
| both | `the_builders_set_one_option_each` | it compares with the default that was changed |

*A mistake, corrected:* the first run for K ρ² used the program built for four points, because both copies shared one build folder. Its result was thrown away, and the run was repeated with a folder of its own.

### 7. The star to t = 50
The speed of the gas inside, which should be zero (root mean square, 10⁻⁴; [short_runs.txt](short_runs.txt)):

| | fixed, h = 0.5 | fixed, 0.25 | evolving, 0.5 | evolving, 0.25 |
|---|---|---|---|---|
| MC | 15.5 | 3.56 | 23.8 | 17.1 |
| MC, four points | 15.8 | 3.60 | 23.6 | 16.9 |
| WENO-Z | 2.66 | 0.99 | 23.8 | 17.1 |
| WENO-Z, four points | 2.46 | 0.93 | 23.1 | 16.9 |

- K ρ² changes these by less than 0.1 %.
- With the spacetime evolving, the central density falls by 7 to 9 % whatever the scheme. The options do not touch that. The grid's edge lies only four units from the star here, and we take that as the *lead*. A larger grid would show it.
- WENO-Z loses more rest mass: 5 to 6·10⁻⁴ against 1·10⁻⁴.

## Better, or only different?
The rule asked for a smaller force at every spacing and reconstruction, no loss at the shock, no new failure, and no worse star.
- **Four points: better in some cases.** They fail the rule with MC (no smaller force; more speed in a fixed spacetime) and are never better at the shock. With WENO-Z and MP5 the force and the speed are smaller at both spacings. The central density is mixed.
- **K ρ²: different.** It matters in the thin gas and in the first cells of the surface, nowhere else.

*Cost:* four points take about half as much time again for a star in an evolving spacetime (3.5 against 2.4 s per step, measured beside other work), and 2.5 times for the fluid alone. Most of it is a power taken four times per face, which could be stored per cell.

## What a long run needs
Not started. One octant, half-width 24, spacing 0.5, to t = 1000, as run C1 of [../PLAN.md](../PLAN.md):

| Run | Why |
|---|---|
| MC, as we are | the reference |
| MC, both options | nearest to the other code's scheme: does the drift then agree with its C1? |
| WENO-Z, and WENO-Z with four points | is the 2.4 worth anything after 1000? |

- *Time:* about 2¾ hours each on three slow threads of this laptop, 4 with four points, estimated from the runs above; four such runs beside each other want 12 threads.
- *Before it:* the other code's C1 with Γ just below 2, and criteria written first. The edge must not decide the answer: so the same four with a fixed spacetime (about a third of the time), beside its F1.
- *No card is needed.* On a card both options would first have to be written and compared there to the last bit.

## Limits
One star, one gas, one level. Refined grids take the options and are covered only by the fluid's own tests of check 6. Four points were not tried next to a black hole beyond the test that they fall back to the mean.
To repeat: `one_step.py`, `short_runs.sh` and `short_runs.py`, the example `star_balance`, and the test `a_blast_wave_in_stretched_coordinates_with_every_scheme`.
