# Reproduction: a binary neutron-star merger

**Question.** Two neutron stars of equal mass orbit each other about three times, merge, form a hot, massive
remnant that collapses to a black hole, and throw out a little matter. Does the software reproduce what the
established codes find for this standard binary: the inspiral and the merger time, the waveform, the remnant's
collapse and the black hole, the conservation of rest mass? Purpose: a **benchmark** (it validates the software's
fluids, refinement and imported initial data against published work, release 0.9).

**The configuration.** The LORENE binary `G2_I14vs14_D4R33_45km` (Meudon group, https://lorene.obspm.fr): two
irrotational stars, a Γ = 2 polytrope with K = 123.6 (G = c = M☉ = 1), gravitational mass 1.515 each in isolation,
baryonic 1.625 each, 45 km apart; M_ADM = 2.998, J = 8.835. It merges after about three orbits (7.5–7.8 ms) and the
remnant collapses at about 19 ms. Published evolutions to compare with:

- Cook et al. 2023 (GR-Athena++, arXiv:2311.04989, sec. 6.1): 7 levels of refinement, outer boundary at 2268 km
  with bitant symmetry, the finest level a static box of ±37 km over both stars, finest spacing 554, 369 and 277 m
  (N = 64, 96, 128), WENO-Z; merger at about 7.5–7.8 ms, collapse at about 19 ms for N = 64.
- Bernuzzi et al. 2014 (BAM, arXiv:1311.4443): Ψ₄ extracted at r = 400.
- Doulis et al. 2022 (BAM, arXiv:2202.08839): BAM:27, 7 levels, the finest at 0.312.
- The CoRe database, BAM:0027.

**Status (16 Dec 2026, release 0.9).** All three resolutions have run through the inspiral, the merger and the
post-merger phase on GPUs (coarse on an RTX 4090, medium on a rented A100, fine on a rented H100). The remnant
collapsed to a black hole in **two** of them: horizon found at t = 4806 (coarse) and t = 3424 (medium). The fine run
has **not** formed a black hole: it was stopped at t = 3534, and its last horizon search, at t = 3528, found none.

| | coarse (N = 64) | medium (N = 96) | fine (N = 128) | published (Cook et al. 2023, N = 64) |
|---|---|---|---|---|
| horizon first found at t | 4806 (23.7 ms) | 3424 (16.9 ms) | none by 3528 (17.4 ms) | about 3860 (about 19 ms) |
| rest-mass change to t ≈ 3400 | −1.0 × 10⁻³ | −1.0 × 10⁻³ | −1.4 × 10⁻³ | |

**The collapse time does not converge.** The order is medium, fine, coarse, so these runs do not yet give a collapse
time; the three were also made by different builds of the 0.9 candidate. A remnant near its collapse limit may
well be this sensitive: in the AthenaK paper (Fields, Zhu et al. 2024, arXiv:2409.10384) the collapse times of its own
resolutions are not in order either, and the authors note that "collapse time is notoriously sensitive to
perturbations". But the published runs of this binary lie within about 2.5 ms of each other (Cook et al. 2023) and
ours 6.8 ms apart, so we don't claim agreement.

**The coarse run after the collapse is not usable for the black hole.** With the 0.9 fixes (below) it now runs to
t = 5000, but its horizon's irreducible mass rises from 2.168 to 2.496 and then falls to 2.048. A horizon's area
cannot shrink, so this is numerical error, most likely under-resolution: the horizon is 2 to 5 cells in radius at
h = 0.375, and the Hamiltonian constraint peaks at 5 × 10⁻² at t = 4848. Don't quote a black-hole mass from this run.
Whether a finer grid cures it is to be checked at higher resolution after release 0.9 (decision D23).

**The rest mass** falls by about 10⁻³ by t ≈ 3400 at every resolution, and the loss does not shrink as the grid is
refined (table). Its cause has not been separated yet: matter leaving the grid, or the fluid's interventions that are
not counted (the guide's fluids chapter, "Interventions that are not counted"). We don't claim rest-mass
conservation to better than this until that is done.

**Memory.** The figures below do not count the copies the GPU keeps for the failure snapshot once a horizon exists
(the finest boxes' last four fine steps, 33 + 5 fields each): about 5 GB more for the medium run's merged box, about
27.7 GB in all, more than the RTX 4090's 25.8 GB. Before the medium run is repeated on that card this has to be
changed (the review of 16 Dec 2026, finding 1.1).

**The inspiral and the merger, compared with the published runs** (`results/README.md`, 16 Dec 2026): the merger
time lies within 0.1–0.2 ms of GR-Athena++ and BAM (ours 8.01 / 8.08 / 7.92 ms at N = 64 / 96 / 128), the frequency
at the merger within 0.1–2 % of the published 1.34 kHz, the peak amplitude inside the published range (also after
about 1.5 % is taken off for the length of the angular vectors of Ψ₄ at r = 400, mended since 0.15; these runs are older), 2.9 orbits.
But merger time, frequency and phase **do not converge** with resolution (the three run files differ in more than the
spacing, and were run by different builds), and about 10⁻³ of the rest mass is lost by the merger, about 10⁴ times
GR-Athena++'s. A clean series of resolutions is the first task of 0.9.1. The comparison of the collapse and the
remnant is still to come.

## Layout

| Folder | What |
|---|---|
| `runs/` | `bns_g2_45km_n64.toml` (coarse, finest spacing 0.375 = 554 m), `bns_g2_45km_n96.toml` (medium, 0.25 = 369 m), `bns_g2_45km_n128.toml` (fine, 0.1875 = 277 m) |
| `data/` | the values `lorene-export` writes for each run file (not in the repository: about 2 GB each; made as below) |
| `results/` | the comparison of the inspiral and the merger with the papers (`README.md`, figures, numbers); what was measured of the atmosphere, the resets and the young black hole ([`atmosphere_and_resets.md`](results/atmosphere_and_resets.md)); the runs' HDF5 files are kept outside the repository (D22) |
| `tools/` | the analysis and figure scripts for `results/` |

## The grids

Our grids differ from Cook et al.'s in two ways. The software has **no bitant symmetry**, so the whole space is
evolved, which doubles the points of every box against a code that keeps z > 0 only. And instead of one static
finest box over both stars, each star has its **own chain** of finest boxes that follows it, inside a common
region one level coarser that holds both chains and in which they merge into one box when the stars meet. The
finest boxes cover a star (coordinate radius about 9.2, 13.5 km) with a margin of about one unit.

| | coarse (N = 64) | medium (N = 96) | fine (N = 128) |
|---|---|---|---|
| finest spacing | 0.375 (554 m) | 0.25 (369 m) | 0.1875 (277 m) |
| levels | 7 | 8 | 8 |
| coarsest spacing, points | 24, 89³ | 32, 65³ | 24, 89³ |
| outer boundary | 1056 (1559 km) | 1024 (1512 km) | 1056 (1559 km) |
| common region | 81³, half-width 30 | 113³, half-width 28 | 145³, half-width 27 |
| chain box per star | 57³, half-width 10.5 | 81³, half-width 10 | 109³, half-width 10.1 |
| points at the start | 4.43 M | 4.15 M | 9.87 M |
| GPU memory at the start (`roemer check`) | 12.7 GB | 12.4 GB | 29.1 GB |
| after the chains merge (estimate for one box of 113³, 161³, 217³; the runs made 137³, 193³, 257³, so too small: `miss/README.md`) | about 16.1 GB | about 22.6 GB | about 55 GB |
| finest-level steps to t = 5000 | 53 333 | 80 000 | 106 667 |
| GPU time (estimate, see below) | about 2 h | about 6 h | about 20 h (on a card with the memory) |

The outer boundary sits at about 1040 (1530 km), against Cook et al.'s 2268 km; the coarse levels are kept small so
that the medium run fits the RTX 4090's 24 GiB (25.8 GB) after the merger, when the two chains become one box of
about 161³ covering the remnant. The coarse and medium files fit (the medium one with about 3 GB to spare after
the merger); the fine file needs about 30 GB at the start and about 55 GB after the merger: a 48 GB card would
carry it to the merger, an 80 GB card (A100, H100) through the collapse. The memory figures count the arrays the GPU
code allocates (`roemer check`: about 2.8 kB per point); the merged box's size follows from the merging rule
(a cube that holds both chains at any orientation about its centre).

**Observers.** `track` (the stars' centres), `fluid` (rest mass, ρ_max, the lapse at the centre), `constraints`
(on the common region), `waves` (Ψ₄'s modes up to l = 4 at r = 100, 200, 300 and 400, the last as Bernuzzi et al.
2014; on the coarse levels, about 12–24 per cell at r = 400, enough for the inspiral, marginal for the ringing
remnant at about 3 kHz), `horizon` (about the centre, from r0 = 2: the collapse at about 19 ms ≈ 3860), `tracers`
(1000 by rest mass, for the ejecta, Bernoulli criterion), `fields` (ρ and α in the orbital plane every 24, for the
visualisations). The fluid: WENO-Z, HLLC and the positivity limiter, the combination the guide recommends for mergers;
hydro-excision inside the horizon where α < 0.2. t_end = 5000 (24.6 ms) covers the collapse and a few ms after.
Z4c with κ₁ = 0.02, κ₂ = 0 (as Cook et al.); 1+log lapse and the Gamma-driver shift ∂_t β^i = ¾ Γ̃^i − η β^i
with η = 0.25 (see "Gauge" below).

**Time estimate.** The 4090 runs Z4c at about 13 ns per point per right-hand side, so a vacuum step (fourth-order
Runge–Kutta, four right-hand sides) costs about 52 ns per point. With the fluid on the cells, a step costs 1.30
times a vacuum step on the processor (measured 15 Dec on two levels of 65³, a TOV star with WENO-Z, HLLC and the
limiter coupled to Z4c against flat space, 12 coarse steps: 139–140 s against 105–110 s with 6 threads; the
fluid's third-order Runge–Kutta has three stages). Taking the same ratio on the card, about 68 ns per point per
step, and counting every level's points times its steps (Berger–Oliger: each level twice as many as its parent),
with the merged box from 7.6 ms on, gives the hours in the table. It leaves out the observers (the state comes
back from the card at each output, the stars' D and ρ after every coarse step) and checkpoints, and assumes the
processor's ratio holds on the card, so read it as an estimate, to be replaced by the first run's own timing.

**Atmosphere.** `rho_atm = 1e-16`, about 10⁻¹³ of the largest density, the top of the range Cook et al. use
(10⁻¹³ to 10⁻¹⁸ of it), with the primitive recovery's fallbacks set apart from the floor at the densities the
earlier 10⁻¹⁰ setting gave them (`[fluid.atmosphere] reset_below = 1e-6`, `cold_below = 1e-4`) and the recovery's
lowest pressure lowered to the atmosphere's own (`pressure_floor = 1e-22`); the guide's fluids chapter, "Atmosphere",
explains what each key does, and [the record of the atmosphere and the resets](results/atmosphere_and_resets.md) why lower floors stopped the runs before. Before (15 Dec, at 10⁻¹⁰) the atmosphere
held 0.95 of rest mass on the coarse grid (0.86 medium), nearly a third of the stars' 3.25 and nearly all of it far
out; now it holds about 10⁻⁶. Measured on the coarse file (processor, 6 threads, t_end = 12, with η = 0.2: see the
gauge note below), at 10⁻¹⁰ and at 10⁻¹⁶:

| | ρ_atm = 10⁻¹⁰ (before) | ρ_atm = 10⁻¹⁶ (now) |
|---|---|---|
| rest mass on the grid at t = 0 (stars + atmosphere) | 4.19968 (3.24801 + 0.95167) | 3.24801 (3.24801 + about 10⁻⁶) |
| rest mass change to t = 12 | −2.6 × 10⁻⁴ | −3.0 × 10⁻⁷ |
| ρ_max at t = 0, 6, 12 | 9.5466, 9.5581, 9.5367 × 10⁻⁴ | the same to eight digits |
| Hamiltonian constraint (rms, common region) at t = 0, 6, 12 | 9.89, 8.43, 7.75 × 10⁻⁵ | 9.89, 8.43, 7.74 × 10⁻⁵ |

The stars' rest mass on the grid, 3.24801, is a little below the data set's 3.25001: the coarse cells at the
stars' surfaces. `roemer check` gives the same memory as before (the atmosphere's options add no arrays).

**Gauge.** The shift's damping η is the one parameter where we cannot simply copy the papers, because their
time stepping differs from ours. The damping term −η β^i is stiff, and an explicit Runge–Kutta scheme integrates it
stably only while η Δt stays below about 2.5 (third order, as the fluid runs use; Schnetter 2010,
arXiv:1003.0859, works the limit out for the Gamma driver). What the reference codes chose:

- GR-Athena++ (Cook et al. 2023 take their Z4c set-up from Daszuta et al. 2021, arXiv:2101.08289, eq. 22):
  η = 2/M with M the total ADM mass, here 2/2.998 = 0.67. But Athena++ steps the whole mesh with one global time
  step (Cook et al. 2023, sec. 6.2: "the global timestep of Athena++"), so its coarse levels never see a large η Δt.
- BAM (Thierfelder, Bernuzzi & Brügmann 2011, arXiv:1104.4751, eq. 15, the code of Bernuzzi et al. 2014 and of
  CoRe BAM:0027): η = 0.3 for its neutron-star binaries; BAM takes Berger–Oliger steps only on the inner levels
  (Bernuzzi et al. 2014, sec. II), so its outer levels too step with smaller Δt than ours.

The software takes Berger–Oliger steps on every level, so the coarsest step here is 6 (coarse and fine files) or 8
(medium). With the software's default η = 2 that is η Δt = 12 and 16, and the first version of these files failed
in its second coarse step (t = 6 to 12) with a NaN at a level-1 cell, on the processor and the GPU alike: √γ becomes
NaN while every evolved value is still finite. We take η = 0.25, close to BAM's 0.3, the same in all three files,
which gives η Δt = 1.5 on the coarsest level of the coarse and fine files and 2.0 on the medium one (BAM's 0.3
would give 2.4 there, too close to the limit). A damping that falls off with radius, as Schnetter proposes, would
allow GR-Athena++'s 2/M near the stars; the software doesn't have it yet. Run files whose η Δt exceeds 2 on the
coarsest level are now refused when they are read.

With η = 0.25 and the atmosphere above, the coarse file runs stably on the processor (15 Dec 2026, 6 threads,
t_end = 36, six coarse steps, 384 steps of the finest boxes, 52 minutes; the chains moved with the stars):

| t | 0 | 6 | 12 | 18 | 24 | 30 | 36 |
|---|---|---|---|---|---|---|---|
| ρ_max (10⁻⁴) | 9.5466 | 9.5590 | 9.5336 | 9.4997 | 9.4543 | 9.4291 | 9.3939 |
| rest mass | 3.248013 | 3.248013 | 3.248013 | 3.248013 | 3.248012 | 3.248005 | 3.247980 |
| star 1's centre (x, y) | (−15.237, 0) | (−15.216, −0.632) | (−15.177, −1.188) | (−15.103, −1.811) | (−14.993, −2.480) | (−14.845, −3.176) | (−14.658, −3.884) |
| \|ψ₄²²\| at r = 100 (10⁻⁷) | 3.55 | 3.72 | 3.92 | 4.02 | 4.15 | 4.27 | 4.45 |

The stars have gone 14.8° round their orbit by t = 36 (Ω t = 18.8° for the data set's Ω, in coordinates that the
gauge still settles); ρ_max relaxes by 1.6% as the coarse surface cells settle, the rest mass changes by
1.0 × 10⁻⁵, the Hamiltonian constraint on the common region is 9.9 × 10⁻⁵ at the start (the observer's next
output, every 48, lies beyond t = 36), and the lapse at the centre stays at 0.820–0.821.

**Smoke test** (15 Dec 2026, processor, 6 threads). The coarse file with the real data evaluated by
`lorene-export` (7 766 425 points and cell centres, 8 minutes with six processes; 1.5 GB of values) and t_end = 6,
one coarse step (64 steps of the finest boxes), in 514 s: the stars' centres agree with the data set's
(±15.23681), the baryon mass on the grid is the data set's 3.25001 plus the atmosphere, the ADM mass from the
conformal factor at r = 950 is 2.99844 (data set 2.99844); after the step the stars have moved to (∓15.217, ∓0.434)
along their orbit, ρ_max 9.5466 × 10⁻⁴ → 9.5518 × 10⁻⁴, the Hamiltonian constraint on the common region 9.9 × 10⁻⁵
at the start, every observer writing (Ψ₄'s (2,2) mode at r = 100: |ψ₄| = 3.5 × 10⁻⁷, 1000 tracers placed, all
bound, no horizon).

## The coarse run's stop at t = 4782 (16 Dec 2026), and the fix

The coarse run (RTX 4090, dissipation 0.5) went stably through the merger and into the collapse, then stopped:
`t = 4782: box (1, 0): con2prim failed inside the matter in box (1, 0), first at (-18.000, 6.000, -6.000): D = NaN,
tau = NaN (densitized; sqrt(gamma) = 1.5310), lapse 0.8644`. Before it the remnant collapsed smoothly: central
lapse 0.313 (t = 4716), 0.244 (4752), 0.182 (4770), 0.128 (4782); ρ_c 2.8 × 10⁻³ → 5.9 × 10⁻³; rest mass constant
(3.24470); H_rms on the common region 1.2 × 10⁻⁴ → 4.2 × 10⁻⁴; no horizon yet.

**Where.** Box indices in messages count from 0: box (1, 0) is the second level, spacing 12 (cell centres at odd
multiples of 6, as (−18, 6, −6)). That point lies under the boxes of spacing 6, 3, 1.5 and 0.75 (level of spacing
1.5: half-width 66), r ≈ 20 from the remnant's centre: on this level the remnant is two or three cells across.

**Why it stopped there.** Berger–Oliger evolves every box's cells, also those under finer boxes, whose values the
restriction replaces after the finer boxes' steps; but a failed recovery anywhere stopped the run, covered or not.
The NaN was made by the level's own step, not by the restriction or the spacetime: the message's time is the start
of the coarse step, so every finer box had passed its own check in the step before and what was restricted into box
(1, 0) was finite; the lapse at the cell, 0.86, is ordinary. In its own step from those values, a level of spacing 12
across a core whose lapse falls from 0.13 at the centre to about 0.8 one point away puts states on faces whose
averaged metric makes them faster than light, the mechanism found in the unstable-star reproduction next to a young black hole (guide,
fluids, "When the star collapses"), and the NaN spreads a few cells per stage. The cell named is not necessarily
the worst one: the GPU reports the first failing cell to record itself.

**Would an earlier horizon search have helped?** Not for this stop: a horizon appears when the central lapse is
about 0.05 (the unstable-star reproduction, and the refined test below: horizon found at α_c 0.048), so at α_c = 0.128 none existed, and
the excision acts only inside one. But the search every 24 M would have found it up to 24 M late, and a fluid left
alone next to a young black hole fails within some 15–25 M at this mass (the unstable-star reproduction: 7–13 M for 1.45 M☉).

**The fix** (guide, fluids, "When the star collapses"): (1) a failed recovery in a cell at least four cells inside
a finer box's active region is reset to the atmosphere and counted (log, progress lines, attribute
`covered_resets`); elsewhere it still stops the run. As GRHydro on Carpet, which skips points restricted from a finer
level when it checks for failures. (2) Once the lapse at the horizon observer's centre is below 0.3, the horizon is
searched every quarter of `every` (here every 6, each coarse step). Both are defaults, so the run file and the
checkpoint are unchanged: the run resumes from its checkpoint with the same file.

**Test** (`runner::refined_fluid` test `a_collapse_with_coarse_levels_goes_through`, `--ignored`): the unstable star
of the unstable-star reproduction (inward kick 0.15) on four levels of 33 points (h = 2 to 0.25, so the two coarse levels see the core as a
cell or two), with this run's numerics (WENO-Z, HLLC, the limiter, dissipation 0.5) and a horizon search every 8.
(Processor, 3 threads, 16 Dec; rerun on the release candidate, see below.) The coarse levels' recoveries first fail in covered cells in the step from
t = 24.5, at the collapsed core, after the horizon has formed (the excision acts only within the horizon's radius,
and the coarse cells next to the centre lie outside it); before the fix that step stopped the run (checked with the covered cells switched off: `t = 24.5: con2prim at D =
NaN … at (1.000, -3.000, -1.000), lapse 0.6688`, a cell of the coarsest level, h = 2, next to the core, with an
ordinary lapse: the signature of the benchmark's stop).
With the fix both cadences complete to t = 45, the black hole's M_irr above 1.3 at the end:

| horizon search | horizon first found | α_c then | covered cells reset (to t = 45) |
|---|---|---|---|
| every 8 (`fast_below_lapse = 0`) | t = 24, r = 1.385, M_irr 1.439 | 0.048 | 24 (all by t = 26) |
| every 2 once α_c < 0.3 (default) | t = 22, r = 0.699, M_irr 1.194 | about 0.07 | 40 (all by t = 28.5) |

The faster search finds the horizon two units earlier and smaller. (Rerun on the release candidate with the later
fixes of 16 Dec, 3 threads, 1123 s for both: the horizons are the same; the counts of covered resets, 3160 and 2376
with the build of the morning, fell to 24 and 40, presumably because the later fixes (zeroed non-finite fluxes, the
strong-field resets) leave fewer covered cells to fail. The test's run file had kept its fluid keys under
`[evolution]` after they moved to `[fluid]`, so it could not start between that move and this rerun; review 1.4.)

## The medium run's spacetime NaN at t ≈ 3960–4004 (16 Dec 2026), and the fix

Resumed from t = 3944 with the strong-field resets, the medium run stopped with the spacetime itself NaN at
(−1.375, 1.875, ±0.1) in the finest box: r = 2.33 from the grid centre, horizon radius 1.86, lapse NaN. Branches
with excision lapse 0.3 and with Courant 0.125 stopped at the same point at t = 4000 and 4004.

**Where the hole was.** The lapse minimum on the finest box (fields output, spacing 0.25) sat at (0, 0) at
t = 3432–3624, then moved along +y: (0, 0.25) from 3672, (0, 0.5) from 3864, (0, 0.75) at 3960; the horizon
finder, still searching about the grid centre, saw its residual grow from 5·10⁻³ (3544) to 2·10⁻² (3952). The
failing point is 1.78 from (0, 0.75): inside the horizon, but outside the excised sphere about the grid centre and
just beyond the strong-field resets (1.2 × 1.86 = 2.23).

**How the NaN reached the spacetime.** Next to the hole a cell's state, subluminal at its own centre, is faster than
light in the metric averaged to a face (√γ changes by a factor of several between neighbouring cells), and that
face's flux was NaN; the resets turned NaN cells within 1.2 horizon radii back into atmosphere, but in cells with
α < 0.2 outside the excised sphere the recovery's cold fallback returned NaN primitives as a success, and their
stress-energy made the spacetime NaN. Separately, that fallback's velocity, |S|/(τ + D + p) with a nearly luminal |S|,
meant W ≈ 740 and a stress-energy some 700 times the cell's energy.

**The fix** (guide, fluids, "When the star collapses"): the horizon search and the excision follow the horizon's
centroid; a face flux that is not finite is zero (BAM's prescription, Thierfelder, Bernuzzi & Brügmann 2011, arXiv:1104.4751, sec. IV.D);
non-finite conserved variables are a failed recovery and a non-finite metric stops the run where it starts; the cold
fallback is capped at W = 10 (IllinoisGRMHD's `GAMMA_SPEED_LIMIT`); the fluid's metric takes χ ≥ 10⁻⁶. All defaults:
the run branches or resumes from its t = 3944 checkpoint with the same file. When a run stops now it writes a
failure snapshot (`failure_<name>_t<time>.h5`: the offending box, its parent, the finest boxes' last four fine steps).

**Test collapse.** The unstable star of the unstable-star reproduction on four levels of 33 points (h = 2 to 0.25), centred 0.37, −0.21, 0.13
off the star so the puncture sits between points, with this run's gauge (η = 0.25), κ₁ = 0.02, dissipation 0.5,
WENO-Z/HLLC/limiter and excision lapse 0.2: horizon at t = 22, then stable to t = 250, where it was stopped
(processor): M_irr 1.461 at t = 28, 1.430 at 52, 1.436 at 250 (the horizon about 5 points in radius; the finder's
residual grew from 2·10⁻³ to 1.2·10⁻²), min χ 4.4·10⁻³, |det γ̃ − 1| ≤ 0.03; the changes above leave it unchanged (they
do not act there), and imposing Z4c's algebraic constraints after every stage changed it by about 1%.

## Dissipation: why 0.5

The first coarse run (15 Dec 2026, RTX 4090) used the software's default Kreiss–Oliger strength, 0.1. After the
merger (t ≈ 1700) the remnant's central lapse developed a fast jitter that grew about twofold every 300 M
(mean |Δα_c| between outputs 6 M apart: 0.004 at t ≈ 1750, 0.015 at 2250, 0.05 at 2600), the Hamiltonian
constraint grew with it, and at t = 3540 the lapse overflowed; the remnant had not yet collapsed. A rerun gave
computationally equivalent values (identical to the last bit). The comparison codes use 0.5 (Cook et al. 2023, the introduction to sec. 4, for all of secs. 4–7; Daszuta et al. 2021, sec. 5;
Hilditch et al. 2013, app. A, in the bulk), with the same normalisation as ours (σ h⁵ (D₊D₋)³/64, Brügmann et
al. 2008, eqs. 62–63). Branched from the same run at t = 1722 with 0.5 (`roemer run --from`), the jitter stayed
at 0.005–0.009 to t = 2700 and H_rms at about 1e-4 (against 3.5e-4 at t = 2592 with 0.1). The run files therefore
set `dissipation = 0.5`, and every resolution is run from t = 0 with it.

## How to run one

From the repository's root, with LORENE and `lorene-export` built (guide, "Binary neutron stars"):

```sh
curl -O ftp://octane.obspm.fr/BinaryNS/GR/Polytrope/gamma2/Irrotation/EqualMass/equal_14vs14/G2_I14vs14_D4R33_45km.tar.gz
tar xzf G2_I14vs14_D4R33_45km.tar.gz                     # resu.d
mkdir -p verification/neutron-star-merger/data
roemer lorene-points verification/neutron-star-merger/runs/bns_g2_45km_n64.toml
lorene-export -j 6 resu.d verification/neutron-star-merger/data/bns_g2_45km_n64.points verification/neutron-star-merger/data/bns_g2_45km_n64.values
roemer check verification/neutron-star-merger/runs/bns_g2_45km_n64.toml
roemer run verification/neutron-star-merger/runs/bns_g2_45km_n64.toml
```

The archive (fetched again on 23 December 2026) has 15 449 616 bytes; SHA-256 of the archive `acfd817bf0d7d93f52818de6bfe15c9b797c3b9a75df20692e29f160a33358d0`,
of `resu.d` `b430a55853e29e2b08af884e33e79d92a0977f1e2877d58b44c3ef411144ad61`. Its own listing (`calcul.d`) gives Ω = 1850.63 rad/s and baryon masses of 1.62501, as
the exported values of the N = 64 run do.

The coarse file has 7.8 million points and cell centres to evaluate, about 8 minutes with six processes; the
medium 7.2 million, the fine 17.2 million.

## The import with boxes that follow the stars

Checked with a synthetic binary: two TOV stars written in the format of `lorene-export` (K = 100, Γ = 2, at x = ∓9, moving at ±0.3 along y, boosted and superposed), with one chain of boxes per star on two levels, coupled to Z4c, to
t = 4. The run matches `kind = "stars"` with the same two stars, which sets up the same superposition without the round trip through LORENE's units, to 2 × 10⁻¹³. The stars move 0.80 along y, and their chains move a cell with
them. A run stopped and resumed is identical to the last bit (`lorene::tests::boxes_follow_imported_stars`). On the GPU the same binary, with tracers and the modes of Ψ₄, gives the processor's output to the last bit, also when stopped and resumed
(test GR16, run without a card through the GPU crate's `emulate` feature); a refined run on two fixed levels likewise (`lorene::tests::a_refined_run_from_imported_data`, GR15).
