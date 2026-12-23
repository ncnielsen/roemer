# The energy in l = 5 to 8 of `roemer cce`: noise of the Cauchy grid, not a fault of the extraction (23 December 2026)

**Observed.** On the M/32 run (`binary_r1_cce_long.toml`) the modes l = 5 to 8 of the output hold 0.0097 (worldtube r = 30) and 0.0080 (r = 50) of radiated
energy, a quarter of what l = 2 to 4 hold (0.0349, 0.0342), and go on after the ringdown. In the catalogue's waveform they are negligible.
That the high-l news is spurious and comes from the record was known since 21 December 2026 (`plan_memory.md`, "Step 2 result"); new here are the size in
energy, the tests with known answers, the link to the grid spacing, and what it means for a user.

## Is it made by the extraction? No.
- **A wave with content in every l is carried exactly.** An l = 2 wave centred 2 off the worldtube's centre (R = 10): the news' relative error in each l from 2 to 8 is
  8·10⁻⁷ to 6·10⁻⁶ (`an_off_centre_wave_is_exact_in_every_l`).
- **A coordinate ripple at l = 8, ω = 1 does not radiate:** after the first hypersurface's transient N(8,0) falls from 2.8·10⁻³ to 10⁻⁷ over 60
  (`a_coordinate_ripple_at_high_l_dies_away`).
- **A ripple that solves no equation does, for ever:** cos(t − r) P₈ added to γ_xx alone, amplitude δ, gives news in l = 6 to 8 of 0.7 δR at R = 15 and 0.5 δR at R = 30,
  linear in δ, the same at l_max 16 and 24. In the binary's record γ_ij carries about 10⁻⁴ per component and l.
- **Settings do not matter** (energy by l, r = 50; in 10⁻⁴):

| | l = 2 | 3 | 4 | 5 | 6 | 7 | 8 |
|---|---|---|---|---|---|---|---|
| default (l_max 24, 12 radial points, du 0.2) | 330 | 2.2 | 4.6 | 5.8 | 8.3 | 19 | 47 |
| l_max 16; du 0.1; 20 radial points; record to l = 12 | 330 | 2.2 | 4.6 | 5.8 | 8.3 | 19 | 47 |
| record to l = 8 | 330 | 2.2 | 4.6 | 5.8 | 8.3 | 19 | 44 |
| record to l = 6 | 330 | 2.2 | 4.7 | 4.9 | 7.2 | 3.5 | 10 |
| record to l = 4 | 330 | 2.2 | 5.2 | 1.1 | 4.7 | 0.0001 | 0.0004 |
| default, r = 30 | 340 | 2.3 | 6.5 | 4.5 | 15 | 21 | 56 |

  The l = 7 and 8 news goes with the record's modes. (A tensor mode l has Cartesian components from l − 2 to l + 2, so a record to l = 4 still feeds l = 6.)

## Where it comes from: short waves the Cauchy grid does not resolve
The record's variation at l ≥ 6 lies at ω of 0.8 to 2.5, about as strong in every l up to 16 (10⁻⁵ to 10⁻⁴), and does not decay after the ringdown. Its frequency
follows the grid: in Ψ₄ (l = 3, 4; r = 30, where the spacing is h) the noise of the inspiral peaks at ω ≈ 1.0 for h = 1 and 1.6 for h = 2/3, so ω h ≈ 1.1 in both, and
its height falls from 2·10⁻⁵ to 8·10⁻⁶. Waves that short hardly travel on a fourth-order grid (their group velocity vanishes near
ω h ≈ 1.4), so they stay. Which part of the grid sends them out (the junk burst, the refinement boundaries, the outer boundary) was not looked for.

## What it means
- **Sums over modes: l = 2 to 4 on this binary.** There the noise is about 1 % of the energy (the rate after the ringdown, l = 2 to 4, times the length of the record); of l = 4 by itself it is a third to a half, so do not read l = 4 alone.
- **The energy-flux memory** sums |N|² over all modes. Over l ≤ 4 instead of 8, ΔJ_E,20 is 0.0633 instead of 0.0623 at r = 30 and 0.0622 instead of 0.0595 at r = 50, and the
  balance-law residual −6.2 % instead of −4.7 %, and −7.3 % instead of −3.1 %. So the noise made the two sides agree **better** than the resolved modes do. Not a new judgement: the marks were set for l ≤ 8.
- **A finer grid** pushes the noise to higher ω and lowers it; how much energy is left at M/48 the run of `plan_waves_infinity_m48.md` will tell.
- `roemer cce` now prints the energy of each l, with a note when l > 4 hold more than 2 % of it, and a note when modes are asked for that the record or `--l-max` cannot carry.

**A second limit, found on the way.** Mode l needs a record to l + 2 (its Cartesian components) and an evolution whose filter keeps l + 1 (`--l-max` of at least l + 3).
Cut at l itself, a pure coordinate ripple at l = 8 left lasting news of 6·10⁻³ (`a_mode_needs_a_record_two_modes_higher`). At the defaults (record 16, l_max 24, output 8) this touches only l = 15 and 16, which are not written.

Reproduce: `cargo test --release -p numerical-relativity high_mode`, with `--ignored --nocapture` for the tables of ripples; `benchmarks/tools/cce_energy.py` for the energies.
