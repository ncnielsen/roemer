# Known limitations

What you need to know before you run: what does not work, what is experimental, and what goes wrong without a message.
The list is grouped by subject. How each area of physics fared against its papers is on the
[Verification](https://numericalsolution.com/verification.html) pages.

## Black holes

- <a id="cells-per-mass"></a>**A black hole that is resolved too coarsely can start to move by itself.** **Use at least 10 cells of the finest spacing per mass, better 12, and more for long runs** (mass ÷ finest spacing; for a binary,
  each hole's own mass), and look at the track of a hole that should be at rest (the [observer `track`](run-files.md#a-run-file)). `roemer check`, and the log of a run at its start, warn of fewer than 10 cells per mass and of a dissipation above 0.1.
  - In our tests with the default dissipation (0.1), one spinning hole at rest with 12 cells drifts by 0.0006 to t = 100; three with 10 cells by 0.009, 0.012 and 0.016, the last still slowly speeding up; with 8 cells one drifts by 0.18; with 5.7 or fewer they run away.
    Ten is not a border below which everything moves and above which nothing does; this rests on a few holes and one grid, and nothing is known beyond t = 100.
  - **The cure is more cells, not less dissipation:** a hole with 4 cells starts to move also without any dissipation, dissipation only starts it earlier. More of it makes things worse (6.4 cells with 0.5: 14 length units by t = 150; 10 cells with 0.5: 0.22 by t = 100), so stay at 0.1 with a black hole.
    The option `dissipation_weight = "sqrt_chi"` weakens what the dissipation does inside the hole; with 4 cells the hole still starts ([Resolution of a black hole](black-holes.md#resolution-of-a-black-hole)). The cause is open.
  - The head-on collisions run so far have 8 cells per mass (one 6.4) and no spin: in the short one (separation 2) the pair's centre stays within 3 × 10⁻⁵ to t = 20, but a hole of this resolution drifts in the test above.
- <a id="off-centre-hole"></a>**A hole off the grid's centre moves towards the centre.** Put a single hole at the middle of the grid, or the boundary farther away than light travels during the run. The outer boundary causes the drift; a farther one delays it and does not remove it.
  `roemer check` warns of a hole at rest that is farther from the middle than 0.8 of its mass, if light reaches the boundary during the run.
  Seen with a hole at rest at z = 1 in a grid that ends at 12, from about t = 12 on: by 0.02 at t = 30 and 0.064 at t = 40, alike with 4, 8 and 10 cells per mass, with and without spin; with the boundary at 24 it has moved 0.0005 instead of 0.019 at t = 30.
  The drift is proportional to the distance from the centre: 6 % of it by t = 40, also for a hole only 0.11 off the centre.
- <a id="ccz4-spin"></a>**With `formulation = "ccz4"` and `kappa3 = 1`, its default, a spinning black hole shrinks and disappears. Set `[evolution.damping] kappa3 = 0.5`, or use Z4c.** Our test is a hole of spin 0.84 at rest, finest spacing 0.024M,
  `kappa1 = 0.02`. With `kappa3 = 1` it had lost 3.4 % of its irreducible mass at t = 101M and a third at t = 200M, and at t = 270M no horizon was found any more. With `kappa3 = 0.5` it had lost at most 0.02 % at t = 101M, and mass and spin agreed with those of the
  Einstein Toolkit's CCZ4 to 0.04 % ([the test](https://github.com/ncnielsen/roemer/blob/main/verification/fuka-hole/PLAN.md)). The Toolkit loses the hole too with `kappa3 = 1`, but more slowly: 1.1 % at t = 101M, and we do not know why ours is faster. `divide_by_lapse` slows the loss and does not stop it.
  The value 0.5 has been tested on this one hole, on two grids to t = 101M and on the coarser one to t = 399M, where it had lost at most 0.07 % and its spin was at most 0.5 % too large. `roemer check` warns of `kappa3 = 1` with a black hole, and the log warns once when `M_irr` of the observer `horizon` has fallen by more than 1 % ([the attribute `<series>_shrinks`](outputs.md)).
- <a id="excision-at-rest"></a>**Black-hole excision works for holes at rest only.** A moving excised hole becomes non-finite on fine grids;
  `roemer run` and `roemer check` warn about a hole with a velocity. Binary black holes cannot be excised: use
  punctures for them ([The generalized harmonic formulation](generalized-harmonic.md)).
- <a id="excised-spin"></a>**Spinning holes with excision are tested only up to a = 0.7M**: in the generalized harmonic formulation to 300M, and at a = 0.37M to
  1000M, where the constraint keeps growing for a cause not yet known; in scalar–Gauss–Bonnet gravity to 100M.
  Higher spins and longer runs are untested.
- **Scalar–Gauss–Bonnet gravity needs a weak coupling and one hole at rest.** A run stops where the equations have
  no solution ([Scalar–Gauss–Bonnet gravity](scalar-gauss-bonnet.md)). With `scalar_scheme = "upwind"` the coupling also acts inside the horizon, down to the excised sphere, and only weak couplings are tested.

## Gravitational waves

- <a id="psi4-finite-radius"></a>**Ψ₄ on a sphere at finite radius is not its value at infinity.** In every code whose tetrad belongs to the grid's observers it is larger by 1/(1 − 2M/R), with R the areal radius: 7 % at r = 30M,
  4 % at 50M, 2 % at 100M; the near zone changes it further. `roemer waves` prints [the values at infinity](waveforms.md); [`roemer cce`](null-infinity.md) computes them.
- <a id="psi4-vectors"></a>**An output without the attribute `psi4_vectors` has a further error:** its angular vectors have unit length in flat space, not in the grid's metric, which makes Ψ₄ and strain at one radius too large by (1 + M/2r)⁴ (again 7, 4 and 2 %) and energies by the
  square of that. `roemer waves` and `nr.waves` divide the factor out and say so. When you read the `waves` series yourself, divide it by (1 + M/2r)⁴, and the `psi4` observer's
  E_rad by the square. A run resumed from a checkpoint of that kind has the attribute `orthonormal from t = …`: rows before that time need the division, rows from it on do not, and E_rad of the `psi4` observer contains both.
- <a id="areal-radius"></a>**The corrections at one radius hold to about 1 %, not better.** The factor (1 + M/2r)⁴ and the areal radius r (1 + M/2r)² that `roemer waves` takes are those of one hole at rest in isotropic coordinates. In an evolved equal-mass binary
  - a corrected Ψ₄ of an output without the attribute is too small by 0.3 to 1.3 % at r = 30 and 0.3 % at r = 50, and an energy made from it by twice as much;
  - the areal radius, for every output, is 0.1 to 0.7 % too large at r = 30 and 0.15 % at r = 50. In energies from one sphere of an output without the attribute this takes back half of the error;
  - extrapolated from r = 30, 40 and 50 at order 1, an output without the attribute gives 2.3 % more energy and 1.9 % more angular momentum than a new run, and in a new output the formula's areal radius makes the energy 1.2 % and the angular momentum 1.0 % smaller than the measured one does.

  For accurate waves run again, or use `roemer cce`.
- **`roemer waves`, the polynomial from spheres at r ≤ 50M:** expect an error of about 5 % in the radiated energy and 10 % in the angular momentum extrapolated to infinity.
  With about 13 samples per period the default, order 2, also spoils the waveform: use `--order 1` or [the formula](waveforms.md). The
  published formula for one sphere, which it prints beside it, is within 0.5 % on a wave with a known answer that has an equal-mass binary's modes. With strong modes l = 3 and 4 at low frequency its error is up to
  3 % at r = 30M and 0.6 % at 50M. On a coarse outer grid the grid's own damping of the waves remains.
  For precise waveforms use the [characteristic extraction](null-infinity.md).
- **Head-on collisions of black holes: do not read the energy near the hole.** From rest at a separation of 12.74M two equal holes radiate 1.009 of the published energy, and holes of mass ratio 1/2 0.994 (Sperhake et al. 2011; 3 % allowed), with a line through the spheres from r = 40 to 60M.
  From r = 25 to 45M the same runs give 1.044 and 1.028. A parabola through all spheres gives 2.5 % less than the line.
- <a id="short-waves"></a>**Short waves are trapped in refined boxes.** A box carries waves that are too short for its coarser neighbour, and they cannot leave it. They show at high l in the extracted waves, so
  [sum over l = 2 to 4](null-infinity.md#which-modes-to-trust) unless you have checked the higher modes. On flat space they can grow slowly by themselves; that they do so on a binary is likely, not shown.
- **Characteristic extraction does not fix the BMS frame**, so the strain's late constant level is not determined. Below the default
  `l_max` (24) the even-l, m = 0 modes drift. A worldtube sphere that crosses the edge of a refinement box leaves a
  slow drift with the boxes' symmetry, and on strongly non-round worldtubes the modes at the filter's edge still grow,
  late in the run.
- **The gravitational-wave memory is compared with a published waveform on one binary only, and passes at one worldtube
  (r = 30):** the series `memory`, the balance-law report and `roemer cce memory`. Noise of the Cauchy evolution in the recorded modes with l ≥ 4 enters it (at
  r = 50 it misses its criterion narrowly), and its [absolute value is not given](null-infinity.md#the-memory-and-the-balance-law).

## Stars of fluid

- <a id="star-drift"></a>**A star in equilibrium drifts.** Coupled to Einstein's equations at spacing 0.375, the central density of the star with ρ_c = 1.28 × 10⁻³ changes by up to 4.3 % in
  4.9 ms, falling steadily, where 3 % is allowed by its criterion. **On one box without refinement two settings together keep it far steadier:** `[fluid] reconstruction = "wenoz"`, and `[fluid.atmosphere]` with `rho_atm = 1e-13` and `threshold = 1.0`. On average from 3.5 to 4.9 ms the density was then off by +0.59 %, and by −3.14 % with the defaults
  ([measured one setting at a time](https://github.com/ncnielsen/roemer/blob/main/verification/side-by-side/star-at-rest-check/PLAN.md)). Without the reconstruction it was −2.32 %, without the atmosphere −1.12 %. These runs had another outer edge and another dissipation than the defaults, which matter little: with the default edge it was +0.48 %, with the default dissipation +0.57 %. On refined boxes the two settings are not yet measured. `roemer check` suggests them for a star on one box.
  **Do not take `"wenoz"` with the default atmosphere for a long run:** on one box the star then lost 1.1 % of its rest mass in 4.9 ms, against 0.04 % with the defaults and 0.00001 % with both settings; `roemer check` warns of it, on refined boxes too. Give the star a wide box: with the outer boundary at 1.5 stellar radii the density also oscillates, by up to 9.5 %. Two causes of the drift with the defaults are shown
  ([all numbers](https://github.com/ncnielsen/roemer/blob/c0782fd4/verification/soft-checks/star_drift/README.md)):
  - the outer boundary condition does not hold the lapse's value at infinity, and the star slowly pushes it up. That is mostly a change of the unit of time, not of the star, and a larger box lessens it: compare
    the areal radius, or divide the lapse by its value at the edge;
  - the default reconstruction of the fluid (MC) makes an entropy error inside the star, which swells by 2.8 % in 4.4 ms while its central density falls. A finer spacing lowers this error, and WENO-Z does not swell the star.
- <a id="star-near-the-edge"></a>**A star at rest drifts when the outer edge is close, and no warning is given.** Keep the edge well away from the star, and compare two sizes of the box ([The outer edge](numerical-options.md#the-outer-edge-of-an-open-box)).
  With the edge at 2.6 times the star's radius the central density changed, on average over t = 25 to 50, by −1.95 % at a spacing of 0.75 and −0.85 % at 0.5 with the default
  `[boundary] kind = "interior_rate"`, and by +0.41 and +0.63 % with `"sommerfeld"`. The change begins when a signal from the edge reaches the star; a farther edge delays it.
  The numbers were measured with the fluid [coupled to the spacetime to fourth order](neutron-star-collapse.md#coupling). With the default coupling the density falls by more, 9 to 11 % and 4 to 5 % in the same time, whether the edge is near or far ([both measurements](https://github.com/ncnielsen/roemer/tree/main/verification/outer-edge)).
- <a id="rest-mass-at-the-floor"></a>**A star loses rest mass where thin matter is reset to the atmosphere:** at rest, 0.01 % by t = 100 with `rho_atm = 1e-10` (0.1 % with WENO-Z), and 1.5 to 6.4 % with `rho_atm = 1e-8`; an unstable star that expands lost 7.7 % by t = 900. `roemer check` warns of an atmosphere as dense as `1e-8` is for this star, and of WENO-Z with the default atmosphere in a run of 4.4 ms or more; of other losses no warning is given. The chapter on fluids explains [how to see and avoid it](neutron-star-matter.md#rest-mass-at-the-floor).
- **An unstable star that expands (migrates) bounces too weakly:** on refined grids at spacing 0.2 the times between its density maxima agree with the published ones, but the maxima are 15 to 26 % too low, and they
  still rise as the grid is refined. The collapse to a black hole meets its criteria.
- **A fast, compact star crossing a box's edge can stop the run**, also with the last step of the `mc`
  prolongation's fall-back. The log counts the cells that fall back ([Interventions](neutron-star-matter.md#interventions)). Two cases have no test:
  the parent's value kept with a table, and with a magnetic field. If a run ends with "con2prim did not converge"
  at a box's edge, try `[fluid] prolongation = "minmod"`.
- **Binary neutron stars: the merger time and frequency miss their criteria.** The benchmark binary merges at 7.92 ms (published limit: 7.80) with a frequency of 1309 Hz at the coarsest
  resolution (published: 1340), and the times at three resolutions (8.01, 8.08, 7.92 ms) do not converge. The cause is not known.

## Neutrinos

- <a id="neutrino-blocking"></a>**Neutrino rates in very dense matter are partly too large, and no warning is given.** Where protons and neutrons are degenerate, both slow the reactions with electrons and positrons (Ruffert et al. 1996, A13 and A14); by default the software counts one of the two. `[neutrinos] nucleon_blocking = "both"` counts [both](neutrinos.md#both-nucleons-in-degenerate-matter).
  For Y_e < ½ the emission of electron neutrinos and the absorption of electron antineutrinos come out too large, for Y_e > ½ the reverse. Estimated with the SFHo table and two simplified remnants of a merger, for the leakage: the total energy lost is off by 2 to 4 %,
  electron neutrinos by 1 to 7 %, electron antineutrinos by 1 to 8 % (too low), and the net loss of lepton number, which changes Y_e, by up to 28 %. No run has been compared, and the effect on a merger with M1, which uses the same rates, is not known.
- <a id="leakage-spacing"></a>**The leakage's luminosities need cells far smaller than a star's grid usually has.** The light of a hot neutron star (1.5 M_sun, 10 MeV, LS220) comes from a layer about 0.15 M_sun thick: cells of 0.6 M_sun give 13 to 20 % of the limit for zero spacing, 0.15 give 59 to 64 %, and only 0.04 comes within 10 %. The optical depth follows the six directions of the grid, so even at that limit the star shines 11 to 18 % less than with depths along the radius.
  `roemer check` warns of a finest spacing of 0.15 M_sun or more ([the study](https://github.com/ncnielsen/roemer/tree/main/verification/neutrino-leakage-convergence)).

## Magnetic fields

- <a id="magnetised-merger"></a>**Do not rely on the magnetic energy or the merger time of a
  magnetised merger.** The magnetic-field module passes its tests against exact solutions, but its comparison with
  a published magnetised merger (Wen et al. 2026) failed on exactly these two quantities. The late
  merger is mostly the coarse grid: at a finest spacing of 295 m instead of 369 m the time is within its criterion, but the number of
  orbits still misses, narrowly
  ([Neutron stars and matter](https://numericalsolution.com/verification/neutron-stars.html)).
- <a id="magnetic-outer-boundary"></a>**The outer boundary makes a spurious magnetic field in magnetised runs.** `roemer check` and the start of a run warn of it when light from a star reaches the boundary before the run ends. This is a fault of `[fluid.magnetic] outer_boundary = "extrapolate"`, the default, and of `"fixed"`; `"gradient"` does not have it, but missed four of its criteria in a neutron-star binary, so it is not the default. Runs that go on long enough for light
  to travel from the star to the outer boundary are affected, above all when matter is near it: with the default the field there can grow until the run stops. Keep the matter
  and its field well inside the box, and [look at the field at the edge](magnetic-fields.md#keep-the-outer-boundary-far-away). A long run with much matter at the boundary has not been examined.
- **A magnetised star at rest loses magnetic energy**, 24.2 % at 369 m and 21.5 % at 221 m in 2.5 ms, and fails its check, which asks for a loss that shrinks on a finer grid. The scheme's own part of the loss does
  shrink; the rest is likely [work that the field does on the star](magnetic-fields.md#does-a-star-at-rest-keep-its-field). A second star, of 1.755 solar masses, fails a blind check by the fault of the outer boundary above.

## Boson stars, Proca fields and light

- <a id="boson-star-collisions"></a>**Collisions of boson stars: the published test has not been made.** One coarse run, at half the resolution of the published head-on collision, merges, forms a horizon
  and runs to its end with `[evolution] dissipation = 0.5`: the horizon's mass is 0.98 of the total (published: 0.99) and the radiated energy 5
  to 10 % below the published value, depending on the radius. That is not a validation.
  - The energies are read at finite radius [with the older angular vectors](#psi4-vectors), and only the one at r = 90 (5 % below) lies far enough inside its box: the readings at 60 and 120 are too small, because their spheres lay 4 cells inside a box's face, where Ψ₄ is not complete (they need [6 cells](run-files.md#a-run-file)).
  - **With the default dissipation (0.1) the same run stops:** a grid-scale mode of the scalar field grows inside the horizon. Use 0.5 for a boson-star run that forms a black hole; it costs a star at rest 0.05 % of its boson number in
    120 time units. Watch where the hole goes: with 0.5 a black hole at rest with 6.4 cells per mass drifted 14 length units by t = 150 ([too coarsely resolved holes drift](#cells-per-mass)).
  - The published resolution needs about 150 GB of memory, because the boxes of two merged stars become one cube that covers both ([Boson stars](boson-stars.md)).
- **Superradiance is compared with a paper at one configuration only** (spin 0.99M, Mμ = 0.4): passed, narrowly and at
  one grid spacing. The finest box must hold the ergoregion; the programs refuse other layouts. It runs [from a program](superradiance.md), not from a run file.

## Cosmology and hyperboloidal slices

- **Cosmology has no refined grids, no dust and no branching from a checkpoint** (nor continuing a completed run). The FLRW exterior is
  experimental, on the processor only, and not yet shown to isolate anything ([Cosmology](cosmology.md)).
- **Hyperboloidal slices are experimental:** the spherically symmetric wave equation in flat spacetime, on the
  processor, without a run file, not coupled to Einstein's equations ([Hyperboloidal slices](hyperboloidal.md)).

## Graphics cards, several computers and Python

- <a id="amd-cards"></a>**On AMD cards the full tests have run on one card, a Radeon RX 9070 XT**, and there completely only with version 0.16; of the 432 GPU tests of 0.17.0, 258 have run and passed, the other 174 have not run. The release integration test has run on the RTX 4090 only. An Instinct MI350X has passed the 30 basic tests of 0.17.1, and an Instinct MI300X those of an earlier version. Other AMD cards are not tested. Run
  the tests on your card first ([how, and what has been tested](https://github.com/ncnielsen/roemer/tree/main/gpu/amd)).
- <a id="several-cards"></a>**One run on several cards is tested on few real computers:** up to four NVIDIA cards in one computer, mostly with version 0.15.0, and one pair of computers, last with version 0.18.0 (black holes, two neutron stars, a magnetised star with a table and neutrinos, and a universe). Light on several cards is tested in
  emulation only. A second computer also takes part in runs with boson stars, Proca stars, light and matter of your own, which are tested in emulation only
  ([Several cards and two computers](gpu.md#several-cards-and-two-computers)).
- **The Python module cannot check or run generalized harmonic and scalar–Gauss–Bonnet files, and has no CCE.**
  Use the program `roemer`; `nr.load` reads its output.
