# More verification, area by area (D94, D95)

24 December 2026. Reading and writing only: nothing was built or run, and the site is not changed. Basis: the tests of `release/0.15.0` (28b5b083), the record of release 0.14, and the site's `data/verification.json` as it is today.

## In short, for the Author

- **The table is thinner than the code.** 46 rows can be added from tests that already exist: 29 exact solutions, 13 regression tests and 4 comparisons with papers. 41 of them are in 0.14 already, 4 are new in 0.15, and one is a bit of both.
- **They fill two of the four columns.** Every area then has an exact solution, and every area but one a regression test. The columns for papers and for other codes stay as thin as they are.
- **They repair nothing.** All 14 failed comparisons with papers stay failed.
- **21 new checks are proposed**, about 62 hours of computing. The first ten take about 19 hours and start with the areas that fail. Hours are guesses unless marked as measured.
- **A few present rows are in the wrong column** ([below](#counted-wrongly-today)). The clearest: a "comparison with a paper" that is one with exact solutions, and one failed merger shown as three failures.

**Two questions.** (1) May the 46 rows go in, the ones from 0.14 at once and the others with 0.15? (2) May the first ten checks be planned, each with its criteria committed before it runs?

## State on 24 December, after D97 to D99

- **On the site** (its commit bca963d, not yet published): 36 new rows from 0.14, 23 exact solutions and 13 regression tests. Nothing was run. The site now counts 24 comparisons with papers (7 passed, 12 failed, 5 in progress), 44 exact solutions (42 and 2) and 30 regression tests.
- **With 0.15** (`site_015.md`): four more exact rows, the published formula in the row on extrapolation, and the blind runs.
- **Left out:** the sound wave, the same test as the density wave already in the table (D94).
- **Next work: five comparisons that need criteria before they count.** For each, set the criteria from the paper, commit them, then run a case whose result nobody here has seen.

| Comparison | What is missing |
|---|---|
| Cold stars, SLy and AP4, against Read et al. 2009 | criteria on record; check 2 below takes four matter laws not computed before |
| Hot stars from the SFHo table, against Cheong & Rosswog 2026 | criteria on record; the test needs the real table and is run by hand |
| Greatest masses of boson and Proca stars (0.633 and 1.058) | criteria on record; both values were known |
| Corrected start data for two stars, against Helfer et al. 2021, Fig. 3 | criteria on record, from the figure |
| Oscillation frequencies, against Font et al. 2002 (2.701 and 1.442 kHz) | a criterion on the frequency itself; the tests ask only for the order against our own linear mode. The row stays under exact solutions and says so |

The rest of this page is the plan as it was written before.

## The table: now and later

Each cell: published results / exact solutions / other codes / own results. The numbers count rows, passed or not.

| Area | Now | After A | After the first ten | After all, with the list of other codes |
|---|---|---|---|---|
| Spacetime: Z4c and CCZ4 | 8 / 0 / 0 / 0 | 8 / 4 / 0 / 1 | 8 / 5 / 0 / 1 | 8 / 5 / 1 / 1 |
| Black holes, horizons, refinement | 2 / 8 / 0 / 2 | 2 / 9 / 0 / 3 | 3 / 9 / 0 / 3 | 3 / 9 / 1 / 3 |
| Fluid and neutron stars | 4 / 3 / 0 / 1 | 5 / 7 / 0 / 2 | 6 / 7 / 0 / 2 | 6 / 7 / 2 / 2 |
| Magnetic fields, tables, neutrinos | 3 / 4 / 0 / 0 | 4 / 10 / 0 / 1 | 4 / 11 / 0 / 1 | 5 / 11 / 2 / 1 |
| Generalized harmonic | 1 / 1 / 0 / 1 | 1 / 1 / 0 / 1 | 2 / 1 / 0 / 1 | 3 / 1 / 1 / 1 |
| Excision | 0 / 2 / 0 / 0 | 0 / 2 / 0 / 1 | 1 / 2 / 0 / 1 | 1 / 2 / 1 / 1 |
| Boson and Proca stars | 1 / 0 / 0 / 0 | 2 / 3 / 0 / 1 | 2 / 4 / 0 / 1 | 2 / 4 / 1 / 1 |
| Two boson stars colliding | 1 / 0 / 0 / 0 | 2 / 1 / 0 / 1 | 2 / 1 / 0 / 1 | 3 / 1 / 1 / 1 |
| Superradiance | 1 / 0 / 0 / 0 | 1 / 1 / 0 / 1 | 1 / 1 / 0 / 1 | 2 / 1 / 1 / 1 |
| Scalar–Gauss–Bonnet gravity | 1 / 1 / 0 / 1 | 1 / 2 / 0 / 2 | 1 / 3 / 0 / 2 | 2 / 3 / 1 / 2 |
| Cosmology | 1 / 1 / 0 / 2 | 1 / 3 / 0 / 3 | 1 / 3 / 0 / 3 | 1 / 4 / 1 / 3 |
| Waves (Ψ₄) | 1 / 1 / 0 / 0 | 1 / 4 / 0 / 1 | 2 / 4 / 0 / 1 | 3 / 4 / 1 / 1 |
| Waves at infinity (CCE) | 2 / 0 / 0 / 0 | 1 / 2 / 0 / 1 | 1 / 3 / 0 / 1 | 2 / 3 / 1 / 1 |
| Memory | 1 / 0 / 0 / 0 | 1 / 1 / 0 / 1 | 1 / 1 / 0 / 1 | 2 / 1 / 1 / 1 |
| Hyperboloidal slices | 0 / 1 / 0 / 0 | 0 / 1 / 0 / 0 | 0 / 1 / 0 / 0 | 1 / 1 / 0 / 1 |
| Checkpoints | – / – / – / 9 | – / – / – / 9 | – / – / – / 9 | – / – / – / 9 |
| **Rows** | **27 / 22 / 0 / 16** | **30 / 51 / 0 / 29** | **35 / 56 / 0 / 29** | **44 / 57 / 16 / 30** |
| **Areas with at least one** | 13 of 15 / 9 of 15 / 0 of 15 / 6 of 16 | 13 of 15 / 15 of 15 / 0 of 15 / 15 of 16 | 14 of 15 / 15 of 15 / 0 of 15 / 15 of 16 | 15 of 15 / 15 of 15 / 14 of 15 / 16 of 16 |

- "After A" also moves the row "known answers" of CCE from published to exact, where it becomes two rows. The other corrections below are not in these numbers.
- The last column assumes that all 21 checks and the 15 problems of the [list of other codes](#other-codes) are done (one serves two areas), whatever they show.
- **A longer table is not a better score.** Regression tests say that nothing has changed, never that the physics is right.

## A. What we have but do not show

The rows are ready in [`plan_verification_coverage_items.json`](plan_verification_coverage_items.json), with every test, file, date, criterion and last record. The part `_draft` of each is to be removed before use.

| Area | Kind | Row | Since | Test | Comes with |
|---|---|---|---|---|---|
| Spacetime: Z4c and CCZ4 | Exact | Four formulations on exact spacetimes | 0.10 | `gauge_waves_converge_for_every_formulation` and 2 more, `convergence_formulations.rs` | 0.14 |
| Spacetime: Z4c and CCZ4 | Exact | The equations, term by term | 0.1 | `z4c_rhs_consistent_with_adm` and 1 more, `z4c.rs` | 0.14 |
| Spacetime: Z4c and CCZ4 | Exact | Constraint damping in CCZ4 and Z4cc | 0.2 | `ccz4_damps_the_z4_constraints_at_the_z4_rates`, `z4c.rs` | 0.14 |
| Spacetime: Z4c and CCZ4 | Exact | The outer boundary lets waves out | 0.1 | `outgoing_pulse_leaves_the_box` and 2 more, `boundary.rs` | 0.14 |
| Spacetime: Z4c and CCZ4 | Own | On the GPU | 0.1 | `gpu_z4c_rhs_matches_cpu` and 3 more, `lib.rs` | 0.14 |
| Black holes, horizons, refinement | Exact | Spin of a horizon in awkward coordinates | 0.6 | `kerr_akv_spin_and_multipoles` and 2 more, `horizon.rs` | 0.14 |
| Black holes, horizons, refinement | Own | Whole runs repeated before every release | 0.7 | `cases r1 and headon`, `reference.toml` | 0.14 |
| Fluid and neutron stars | Published | Mass and radius of cold neutron stars, two matter laws | 0.9 | `sly_mass_and_radius_match_read_et_al`, `fluid3d.rs` | 0.14 |
| Fluid and neutron stars | Exact | Four relativistic shock tubes, every reconstruction and solver | 0.9 | `shock_tubes_against_the_exact_solution` and 1 more, `tests.rs` | 0.14 |
| Fluid and neutron stars | Exact | Order of each reconstruction on a smooth wave | 0.9 | `convergence_on_a_smooth_wave`, `tests.rs` | 0.14 |
| Fluid and neutron stars | Exact | Nothing is lost across a refined box | 0.9 | `refluxing_conserves_mass_momentum_and_energy_in_flat_space`, `tests.rs` | 0.14 |
| Fluid and neutron stars | Exact | Tracer particles follow the flow | 0.9 | `rotation_follows_circles_to_second_order`, `tests.rs` | 0.14 |
| Fluid and neutron stars | Own | Collapse of an unstable star, repeated before every release | 0.7 | `case star`, `reference.toml` | 0.14 |
| Magnetic fields, tables, neutrinos | Exact | Magnetised shock tube | 0.10 | `brio_wu_shock_tube_against_the_exact_solution`, `tests.rs` | 0.14 |
| Magnetic fields, tables, neutrinos | Exact | Neutrinos inside matter | 0.10 | `diffusion_limit` and 4 more, `tests.rs` | 0.14 |
| Magnetic fields, tables, neutrinos | Exact | Neutrino losses by the simple scheme (leakage) | 0.10 | `an_optically_thin_gas_cools_as_the_one_zone_equations` and 3 more, `tests.rs` | 0.14 |
| Magnetic fields, tables, neutrinos | Exact | Conservation with field and neutrinos | 0.10 | `field_loop_keeps_div_b_at_round_off` and 2 more, `tests.rs` | 0.14 |
| Magnetic fields, tables, neutrinos | Exact | A star’s twisted field starts in balance | 0.15 | `the_twisted_torus_is_in_equilibrium`, `magnetised_star.rs` | 0.15 |
| Magnetic fields, tables, neutrinos | Exact | The outer boundary makes no magnetic field, with the option <code>a_outer = "gradient"</code> | 0.15 | `a_gauge_wave_leaves_no_field_at_the_outer_boundary`, `outer_boundary_tests.rs` | 0.15 |
| Magnetic fields, tables, neutrinos | Published | Hot stars from a nuclear table | 0.10 | `sfho_hot_stars`, `isentrope.rs` | 0.14 |
| Magnetic fields, tables, neutrinos | Own | On the GPU | 0.10 | `gpu_magnetised_blob_matches_cpu` and 4 more, `tests.rs` | 0.14 |
| Excision | Own | On the GPU | 0.11 | `gh2_excised_black_hole_bit_for_bit` and 2 more, `gh.rs` | 0.14 |
| Boson and Proca stars | Published | Greatest masses of the two families | 0.10 | `mini_maximum_mass` and 1 more, `tests.rs` | 0.14 |
| Boson and Proca stars | Exact | Star data satisfy Einstein’s equations | 0.10 | `initial_data_constraints_converge` and 1 more, `tests.rs` | 0.14 |
| Boson and Proca stars | Exact | The field equations on an exact star | 0.10 | `right_hand_side_rotates_the_boson_star` and 2 more, `convergence_boson_star.rs` | 0.14 |
| Boson and Proca stars | Exact | A star at rest stays at rest | 0.10 | `stable_star_stays_in_equilibrium` and 2 more, `tests.rs` | 0.14 |
| Boson and Proca stars | Own | On the GPU | 0.10 | `gpu_complex_scalar_rhs_matches_cpu` and 5 more, `tests.rs` | 0.14 |
| Two boson stars colliding | Published | Better start data for two stars | 0.10 | `adjusted_superposition_reduces_hamiltonian`, `tests.rs` | 0.14 |
| Two boson stars colliding | Exact | Total mass of a pair, whatever the coordinates far away | 0.14 | `the_mass_does_not_depend_on_the_coordinates_far_away`, `adm_far_tests.rs` | 0.14 |
| Two boson stars colliding | Own | On the GPU | 0.14 | `gpu_adjusted_binary_far_metric_mass_matches_cpu`, `far_metric_tests.rs` | 0.14 |
| Superradiance | Exact | The massive vector field without a hole, and its background | 0.12 | `massive_plane_wave_converges_at_fourth_order` and 2 more, `superradiance_tests.rs` | 0.14 |
| Superradiance | Own | On the GPU | 0.12 | `sr1_tree_bit_for_bit`, `superradiance.rs` | 0.14 |
| Scalar–Gauss–Bonnet gravity | Exact | The scalar field of a hole at weak coupling | 0.11 | `gauss_bonnet_scalar_of_black_holes` and 2 more, `tests.rs` | 0.14 |
| Scalar–Gauss–Bonnet gravity | Own | A whole run repeated before every release | 0.13 | `case sgb`, `reference.toml` | 0.14 |
| Cosmology | Exact | A sound wave in the radiation | 0.11 | `sound_wave_converges`, `tests.rs` | 0.14 |
| Cosmology | Exact | A universe that grows ten thousandfold | 0.15 | `a_universe_grows_ten_thousandfold`, `cosmology_floor.rs` | 0.15 |
| Cosmology | Own | A whole run repeated before every release | 0.13 | `case sigw`, `reference.toml` | 0.14 |
| Waves (Ψ₄) | Exact | Energy and spin carried by the waves of a known source | 0.1 | `circular_binary_energy_and_angular_momentum` and 1 more, `psi4.rs` | 0.14 |
| Waves (Ψ₄) | Exact | Extrapolation to infinity of a known wave | 0.6 | `extrapolation_recovers_the_wave_at_infinity` and 1 more, `waveforms.rs` | 0.14, a part with 0.15 |
| Waves (Ψ₄) | Exact | How much Ψ₄ near a hole differs from Ψ₄ at infinity | 0.15 | `psi4_at_finite_radius_against_infinity`, `psi4.rs` | 0.15 |
| Waves (Ψ₄) | Own | On the GPU | 0.1 | `gpu_weyl_and_sphere_match_cpu`, `lib.rs` | 0.14 |
| Waves at infinity (CCE) | Exact | Known waves carried to infinity | 0.12 | `linearized_bondi_sachs_solution` and 2 more, `tests.rs` | 0.14 |
| Waves at infinity (CCE) | Exact | A hole seen from moving coordinates radiates nothing | 0.12 | `rotating_schwarzschild_radiates_nothing` and 2 more, `tests.rs` | 0.14 |
| Waves at infinity (CCE) | Own | The binary’s waves at infinity, repeated before every release | 0.13 | `case r1, quantities cce_*_news22_*`, `reference.toml` | 0.14 |
| Memory | Exact | Memory of a known wave | 0.12 | `energy_flux_memory_of_a_single_mode` and 1 more, `tests.rs` | 0.14 |
| Memory | Own | The binary’s memory, repeated before every release | 0.13 | `case r1, quantities cce_*_dh20`, `reference.toml` | 0.14 |

**What to know before taking them over**

- **The record is weak on numbers.** For the processor and graphics-card suites, 0.14 records only how many tests passed. Measured orders come from the audit of 19 December or from the test's own text. Only the release integration test keeps each number.
- **Dates:** most tests carry 19 December 2026, the day the repository was put together again; many are older. "Since" is the first release that contains the test.
- **Four rows are comparisons with papers without a criterion on record** (cold stars, hot stars, greatest masses, start data for two stars). They are written as "tested". The site's builder counts "tested" as passed: they must not raise the number of passed comparisons.
- **Two tests do not run with the suite:** the hot stars, which need the real table, and the order of the star at rest. Both are run by hand and not in the 0.14 record.
- **Weakest rows,** to leave out if fewer are wanted: tracer particles, the sound wave.
- **Left out on purpose:** parsers, file formats, refusals and resumed runs; the test that density waves agree with second-order theory, whose limit of 30 % is too wide; the collapse of an unstable boson star, which is only a plausibility check; every further test of something already in a row.
- **Nothing was found** for generalized harmonic beyond its present rows, nor a regression test for hyperboloidal slices.

## B. What is missing

Papers were opened on 24 December, and figure, table or equation numbers are from there. "Card" is the RTX 4090. **Every run needs a plan with its criteria first.**

### The first ten: failed areas and basics first (D70, D77)

| | Area, kind | Check and source | What it shows that the others cannot | Hours | New code |
|---|---|---|---|---|---|
| 1 | Waves (Ψ₄), published | **The ringing of the hole after a head-on collision.** Frequency and damping of the (2,0) wave against Mω = 0.3737 − 0.0890i for a hole without spin (Berti, Cardoso & Starinets 2009, [arXiv:0905.2975](https://arxiv.org/abs/0905.2975)) | Whether the wave itself is right, apart from the extrapolation that fails. The record exists (`head_on_waves_far.h5`, radii 10 to 30); its ringing has not been measured in the notes | 0.5 processor | a short script |
| 2 | Neutron stars, published | **Four more matter laws:** MPA1, H4, ENG, MS1. Greatest mass, and radius at 1.4 solar masses (Read et al. 2009, [arXiv:0812.2163](https://arxiv.org/abs/0812.2163), Table III) | Soft and stiff matter; no test compares these four. A blind partner for the "tested" row on SLy and AP4 | 0.2 processor | no: the test's loop with other names |
| 3 | Spacetime, exact | **Gauge wave along the diagonal** of the grid, amplitude 0.01 and 0.1. A two-dimensional wave is a standard test (Babiuc et al. 2008, [arXiv:0709.3559](https://arxiv.org/abs/0709.3559), Fig. 8, amplitude 0.5) | Mixed derivatives in a strong wave: our gauge waves run along an axis, where these vanish | 1 processor | small: turned start data |
| 4 | Magnetic fields, exact | **Magnetised gas falling into a black hole** (Mösta et al. 2014, [arXiv:1304.5544](https://arxiv.org/abs/1304.5544), Sec. 5.7, Eqs. 102–104). A radial field must not change the known flow | Magnetic field in strong gravity with an exact answer. Our magnetised star has none, and it fails | 3 processor | small: a field on the existing test of the flow |
| 5 | Excision, published | **A spinning hole for a long time.** Spin (0.1, 0.2, 0.3)M; in the paper the constraint error neither grows nor fails to converge up to 10 000M (Lindblom et al. 2006, [arXiv:gr-qc/0512093](https://arxiv.org/abs/gr-qc/0512093), Fig. 2). Ours to 1000M | Whether the slow growth we see at spin 0.7M is ours. **A miss is likely** | 6 card | no, if a tilted spin can be set; otherwise small |
| 6 | Boson stars, exact | **A moving star.** The boosted star is itself an exact solution: at speed 0.1 it must keep its size, number and speed | Matter that moves through the grid with its gravity. All present stars stand still | 4 card | no |
| 7 | Black holes, published | **The final shape of a single hole** in the moving-puncture gauge: throat at R = 1.31241M, lapse 0.376179 on the horizon (Hannam et al. 2008, [arXiv:0804.0628](https://arxiv.org/abs/0804.0628), after Eq. 39) | The gauge every binary of ours uses, with six printed digits. Must use the same slicing condition as the paper | 1 card | small: two numbers read from the grid |
| 8 | Generalized harmonic, published | **Gauge wave over 1000 crossing times** against another harmonic code (Babiuc et al. 2008, Fig. 7, amplitudes 0.01 and 0.1) | The full equations in a long run. The present paper row concerns only the damping rates. That code is of second order, so ours should have the smaller error | 1 processor | no (`gh/testbeds.rs`) |
| 9 | Scalar–Gauss–Bonnet, exact | **Scalar field of a spinning hole at weak coupling:** average over the horizon 1.627 λ/M² at spin 0.7M (the integral in our guide; it is worth checking by a second hand) | An exact answer for the whole run, at a coupling of 0.001M². The comparison with the paper has no error bar | 1.5 card, from a measured 14 min at 0.1M | no |
| 10 | Waves at infinity, exact | **Robinson–Trautman waves** (Moxon et al. 2021, [arXiv:2110.08635](https://arxiv.org/abs/2110.08635), Sec. V B, Eqs. 53–56, Fig. 13) | Strong waves with a known, non-zero answer. Our known waves are weak, and our strong-field cases radiate nothing | 1 processor | medium: the solution on the sphere |

**Together about 19 hours:** 6.7 processor, 12.5 card. Checks 1, 2, 8 and 9 need no new physics code and little time: they can go first on any free evening.

### After that: breadth

| | Area, kind | Check and source | What it shows that the others cannot | Hours | New code |
|---|---|---|---|---|---|
| 11 | Superradiance, published | Two more field masses, Mμ = 0.3 and 0.5, at spin 0.99M (Dolan 2018, [arXiv:1806.01604](https://arxiv.org/abs/1806.01604), Fig. 1; East 2017, [arXiv:1705.01544](https://arxiv.org/abs/1705.01544), Fig. 3) | Whether the 4.7 % we are low is the same elsewhere. Numbers must be read from figures | 6 card, from a measured 2.7 h a run | no |
| 12 | Hyperboloidal, published | Ringing of a black hole and its slow fading, at infinity and near the hole (Zenginoğlu 2008, [arXiv:0810.1929](https://arxiv.org/abs/0810.1929), Table I: 0.747343, 0.177925 for a hole of mass ½) | The first black hole on these slices; now flat space only | 0.1 processor | **medium: a new equation** |
| 13 | Cosmology, exact | Waves from density waves of equal strength at all lengths: 0.8222 A² (Kohri & Terada 2018, [arXiv:1804.08577](https://arxiv.org/abs/1804.08577), Eq. 31) | Tests our second-order reference, by which the paper comparison is divided. Not a test of full gravity | 1 processor | small: this spectrum |
| 14 | Memory, published | A second waveform, with spin or unequal masses (Mitman et al. 2021, [arXiv:2011.01309](https://arxiv.org/abs/2011.01309), Table III lists 13) | Everything on memory now rests on one binary. **Not checked:** which of the 13 can be downloaded | 1 processor | no |
| 15 | Magnetic fields, published | Magnetic explosion and rotor in flat space (Mösta et al. 2014, Figs. 5–8) | Strong fields across the grid in two dimensions, where codes break | 3 processor | small: start data |
| 16 | Scalar–Gauss–Bonnet, published | The hole's loss of mass and spin while the scalar grows (East & Ripley 2021, [arXiv:2011.03547](https://arxiv.org/abs/2011.03547), Fig. 2, second and third panels), spins 0.5 and 0.7 | The effect of the scalar on gravity. The present row reads the scalar only. Our value without spin is known already and must not be the judged one | 2 card | no |
| 17 | Waves (Ψ₄), published | Recoil of an unequal binary at mass ratio 2: about 157 km/s ± 6 % by the paper's fit (González et al. 2007, [arXiv:gr-qc/0610154](https://arxiv.org/abs/gr-qc/0610154), Fig. 2 and its fit) | How different modes add up; zero for every binary we have run. **Uses the planned blind run at mass ratio 2**, no run of its own | 1 processor | small: momentum of the waves |
| 18 | Waves at infinity, published | The same blind binary, carried to infinity, against SXS:BBH:2425 | A second binary for this method. **Only if recording spheres are added to that run before it starts;** its plan is already committed and has none | 3 processor | no |
| 19 | Generalized harmonic, published | A hole struck by a wave rings at 0.376 − 0.089i (Lindblom et al. 2006, Fig. 3) | Waves in this formulation, which cannot read Ψ₄ yet | 6 card | **medium: Ψ₄ here** |
| 20 | Two boson stars, published | Two *mini* stars from 101M apart (Helfer et al. 2021, [arXiv:2108.11995](https://arxiv.org/abs/2108.11995), Fig. 6 top), finest spacing M/12.7 | The published pair we cannot afford needs up to M/68.8. **But** waves are read at 300M, so the box is large: a memory trial first | 20 card, very uncertain | no |
| 21 | Hyperboloidal, own | Store one value and repeat it | Fills the last empty cell of our own results; shows only that nothing has changed | minutes | a few lines |

**All 21: about 62 hours,** 16 processor and 46 card; check 20 alone is a third.

**Considered and not proposed**
- *Two Proca stars colliding* (Sanchis-Gual et al. 2019, arXiv:1806.07779): the guide has no start data for a pair, and the paper's own data violate the constraints.
- *The greatest recoil*, 175.2 ± 11 km/s at mass ratio 0.36: a night on the card for what check 17 shows without a run.
- *More published stars* for boson and Proca stars: the blind runs now under way cover them.
- *A moving hole cut out of the grid:* it fails already and needs a repair, not another check.

### Other codes

Not repeated here. The list on `verify/side-by-side-0.16` has 15 problems in 14 areas, about 70 hours without the two boson stars. `plan/papers-own-codes` (35a29baf) adds the papers' own programs. For hyperboloidal slices one search found no public code. For Proca stars the list has none.

### Where no check makes sense

| Cell | Why |
|---|---|
| Checkpoints: papers, exact solutions, other codes | does not apply: a resumed run can only be compared with our own straight run |
| Two boson stars: an exact solution of the collision | none exists; only the start data have exact checks |
| Memory, superradiance, cosmology, extrapolated waves: a second simulation | not found; the list compares with a model, a theory or an analysis tool, which is weaker |

## Order

1. **The 41 rows that are in 0.14** can go to the site now. The other five go with 0.15.
2. **What is planned already comes first:** the star at rest, the unstable star, the blind runs. None of the 21 replaces a failed comparison.
3. **Checks 1, 2, 8, 9** (3.2 h, no new physics code), then 3, 4, 7 and 10, then 5 and 6, which hold the card for ten hours.
4. **Decide on check 18 before the blind binary starts.** Afterwards it costs a run of about 11 hours.
5. **Then breadth,** 11 to 21, with 20 last.

## Counted wrongly today

| Row | What is wrong | Suggestion |
|---|---|---|
| CCE, "known answers" | filed under papers, compared with exact solutions | exact; comparisons with papers become 26 instead of 27, and 8 passed instead of 9 |
| The magnetised merger (Wen et al. 2026) | three failures for one problem | one row with its history (D94): 12 failures instead of 14 |
| "Mesh refinement", "Two chains of boxes", "Initial data on refinement boxes", and the scalar–Gauss–Bonnet "equations" | filed as exact, but compared, wholly or in part, with our own finer grid | name it in the row, or file under own results |
| "BSSN beside Z4c" (black holes) | it is about the spacetime, and mixes three kinds of comparison | move; split |
| "Exact matter waves" (neutron stars) | a scalar and an electromagnetic field, no fluid | boson stars, or an area of its own |
| "Oscillation frequencies" (neutron stars) | compared with published mode calculations, filed as exact | published |
| "A magnetised star at rest" | a test of convergence, not of an exact solution | say so in the row |
| "On the GPU" (harmonic) | also covers excision, whose cell is empty | split, as drafted |
| "Pictures of a cosmological run" | about files, not physics | remove from this table |
| Checkpoints, nine rows | several are about damaged files and refusals | about three rows: resumed runs, other devices, refusals |
| "Tested" and "plausibility" | the site's builder counts them as passed | count them apart |

**An overlap to know of:** the paper rows on gauge waves, the linear wave and Gowdy are exact solutions too. The empty cell "exact" for the spacetime was a matter of filing, not of missing tests.
