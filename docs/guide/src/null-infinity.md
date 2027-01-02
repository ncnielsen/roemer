# Waveforms at null infinity: Cauchy-characteristic extraction

The `waves` observer measures Ψ₄ on spheres at finite radius and extrapolates in 1/r. That works well for the
dominant modes, but it assumes things about the gauge far out, and it loses the slowly growing parts of the strain
(the memory). Cauchy-characteristic extraction (CCE) avoids both: it takes the metric on one sphere, the
*worldtube*, and solves Einstein's equations again on outgoing null cones from that sphere out to future null
infinity, where the waveform is defined without ambiguity (up to the BMS freedom). It is also free of the
[difference between a finite radius and infinity](known-limitations.md#psi4-finite-radius) that Ψ₄ of the `waves` observer has. Roemer does this in two steps.

1. During the run, the observer `cce_worldtube` records the metric and its radial derivatives on the worldtube.
2. Afterwards, `roemer cce RUN.h5` runs the characteristic evolution and writes the strain h, the news N and Ψ₄
   at null infinity, mode by mode.

## Recording the worldtube

```toml
[[observe]]
kind = "cce_worldtube"
every = 0.5          # time between samples (the characteristic evolution interpolates in time)
radius = 50.0        # the worldtube's coordinate radius
l_max = 16           # angular resolution of the record (default 16)
# n_theta = 48       # rings of the sphere it is read from, 2 n_theta points on each (default 48, or 2 (l_max + 1) if that is more)
# centre = [0.0, 0.0, 0.0]   # default: [grid] centre
```

The observer works on refinement boxes of vacuum spacetime (black holes, the fundamental fields) and of stars. It
takes the finest level that has one box holding the whole sphere with the margin of its stencils, interpolates
γ_ij, α, β^i and their gradients to a Gauss–Legendre grid on the sphere, and writes the spherical-harmonic
coefficients of twenty functions per sample: γ_ij, ∂_r γ_ij, β^i, ∂_r β^i, α and ∂_r α. Time derivatives are not
recorded: `roemer cce` interpolates the coefficients in time (an 8-point Lagrange polynomial) and differentiates
that polynomial, so any gauge and any formulation can supply data. Sample often enough to resolve the waves in
time: `every` at most about a tenth of the shortest period you care about. `roemer cce` warns of a gap in the samples, which it
interpolates across.

The sphere has more rings than the l_max + 1 that its coefficients need, so that [short waves in the fields](outputs.md#waves-short-waves) are not taken for low modes;
`n_theta` changes neither the number of coefficients nor the size of the file. `roemer check` and the start of a run warn of an `n_theta` below 48, and the
attribute `<series>_rings` of the output says how many there were.

Choose a radius that is outside the strong field and well inside the outer boundary, with a few cells of margin
on the level that holds it. Larger is not always better: the level holding a large sphere is coarse. For the R1
binary (outer boundary at 80 M), record two radii (two observers, each with a `name`), 30 and 50 M on levels 0–1, to check that the result does not depend on the choice, and take the waveform from the outer one.
**r = 30 is too near for a strain good to 10⁻³:** there finer settings of `roemer cce` change the strain by 2 % of its largest value, at r = 50 by 0.14 % (R1 at M/32, l = 2 to 4; [the numbers](https://github.com/ncnielsen/roemer/blob/1ab53372/verification/side-by-side/waves-at-infinity/README.md)).

## Running the extraction

```
roemer cce RUN.h5 [--series NAME] [--radius R] [--l-max 24] [--radial 12] [--dt 0.2]
                  [--t-start T] [--t-end T] [--l-out 8] [--mass M] [--filter replace|remove] [--out FILE.h5]
roemer cce memory CCE.h5 [--mass M] [--out FILE.h5]
```

| Option | Meaning |
|---|---|
| `--series` | The observer's series: its `name`, or `cce_worldtube` for an observer without one. Without this option the file's single worldtube is taken, whatever its name; of several, the one recorded at `--radius`; otherwise the command lists them with their radii |
| `--radius` | For a file with several worldtubes, without `--series`: takes the series recorded at that radius. The radius is read from the file's attribute `<series>.radius`; another one is refused. A file without the attribute needs this option |
| `--l-max` | Angular resolution of the characteristic evolution (spin-weighted harmonics up to l_max; default 24). Keep it above the record's l_max: a record of l_max 16 evolved at l_max 16 drifts in the even-l, m = 0 strain (see "Resolution" below) |
| `--radial` | Gauss–Lobatto points from the worldtube to null infinity |
| `--dt` | Time step (classical 4th-order Runge–Kutta), also the spacing of the output |
| `--t-start`, `--t-end` | The retarded times evolved (default: the whole record). The evolution starts at the first recorded sample at or after `--t-start`, and the first hypersurface is set there as it is at the record's start; a later start lets the Cauchy run's junk radiation and the gauge's first adjustment pass the worldtube first (see the transient under "First hypersurface") |
| `--l-out` | Modes written, 2 ≤ l ≤ l_out |
| `--mass` | The mass that sets the unit of the memory report's window ([−50, +80] M about the news peak; default 1) |
| `--filter` | How the modes above the filter leave the evolved fields after each step: `replace` (default) or `remove`, which keeps rounding from adding up ([below](#rounding-over-many-steps)) |
| `--out` | Output file (default `RUN_cce.h5`; `RUN_cce_N.h5` for the series `cce_worldtube_N`, and `RUN_NAME.h5` for another name) |

The output has four series, `strain`, `news`, `psi4` and `memory` (the energy-flux memory J_E, below), each with the
column `u` (the asymptotically inertial retarded time) and `l{l}m{m}_re`, `l{l}m{m}_im` for every mode, and the
balance-law report as attributes `memory.*`. `roemer cce memory CCE.h5` computes the memory and the report from an
existing output (with `--out`, it writes the output with the series `memory` added).

CCE is post-processing on the processor: each null hypersurface holds 1250 angular points at the default `--l-max` times a dozen
radial ones, so a binary's worth of data takes minutes. No GPU is needed or used.

## Rounding over many steps

After each step the extraction takes the highest angular modes out of the evolved fields, because otherwise the strain of a binary can grow without bound.
By default it writes each field anew from the modes that stay. That leaves a small rounding error, nearly the same at every step, so half the time step gives twice the error.
With `--filter remove` it computes the highest modes alone and subtracts them. The other modes are not touched, and the error does not add up.

On an exact wave of Robinson and Trautman (news up to 0.03, `--l-max` 16) the error of the news after 250 steps of 0.01 is 4·10⁻¹² with `remove` and 2·10⁻¹⁰ with `replace`
([the numbers](https://github.com/ncnielsen/roemer/tree/main/verification/cce-rounding-0.20)).

Use it when rounding is what limits you: for a comparison with an exact solution, or a test of convergence with very small time steps. For the waves of a binary the default is enough,
since the errors of the recorded sphere are far larger than this. The option changes results only by rounding, and the output's attribute `cce` says so when `remove` was used.

## Which modes to trust

**Sum over l = 2 to 4 unless you have checked the higher modes.** The extraction is exact for solutions of Einstein's equations, at l = 8 as at l = 2 (tests with
known answers). But a Cauchy grid also carries short waves that it doesn't resolve, with ω times the spacing at the worldtube about 1.1 (measured at r = 30), after the initial burst and for the rest of
the run. They solve no equation, they are about equally strong in every l, and on the way to null infinity the news
multiplies them by about l². For the equal-mass binary R1 at M/32 they put a quarter as much energy into l = 5 to 8 as the waves have in l = 2 to 4,
where a real binary of this kind has almost none; in the sum over l = 2 to 4 the noise is about 1 %. No option of `roemer cce` removes that; a finer Cauchy grid lowers it.

These short waves are trapped in the refined boxes: a box carries waves that are too short for its coarser neighbour, and they cannot leave it. On flat space such trapped waves can grow slowly by
themselves; on a binary that is likely, but not shown. On flat space more dissipation (`[evolution] dissipation`) lowers them. We do not recommend that for black holes:
in one coarse test (6.4 cells per mass) with dissipation 0.5 a hole at rest drifted 14 length units by t = 150, 0.31 with 0.1 ([too coarsely resolved holes drift](known-limitations.md#cells-per-mass)). It also costs physical waves, by an estimate about 4.5 % of the (2,2) wave at r = 50.

`roemer cce` prints the radiated energy of each l (attributes `energy.l2`, `energy.l3`, …) and a note when l > 4 hold more than 2 % of the energy of l ≤ 4.
Two checks tell noise from waves: noise goes on after the ringdown, and it changes with the worldtube's radius. If your binary radiates in high modes (unequal masses, eccentric or
fast orbits), make these checks before you believe either answer.

Mode l also needs a record up to l + 2 (`l_max` of the observer), because the metric is recorded in Cartesian components, and `--l-max` of at
least l + 3. The defaults (16 and 24) carry the output's l ≤ 8 with room to spare; otherwise the command prints a note.

The repository has the numbers for [the energy in l = 5 to 8](https://github.com/ncnielsen/roemer/blob/main/verification/orbiting-binary/results/cce/high_modes.md).

## Diagnostic options

Diagnostic options of `roemer cce` (for checks, not routine use): `--l-filter L` (default l_max − 2), `--l-record L`
(the recorded modes used, default l ≤ l_filter: modes the filtered evolution cannot follow spoil the memory), `--n-phi N`
(points per ring of the angular grid, default 2 l_max + 2: an even number keeps the parity of m exact for data with
that symmetry; an odd number lets aliasing seed odd m from even-m data). Check the odd-m content where the
configuration's symmetry says it vanishes.

## The memory and the balance law

The memory is compared with SXS:BBH_ExtCCE:0001 on one binary. It passed at the worldtube r = 30, on the second
judgement; at r = 50 the energy-flux
memory misses its criterion narrowly (see
[Waves and null infinity](https://numericalsolution.com/verification/waves.html)). Compared are the growth of h₂₀
across merger and ringdown, the energy-flux balance law and the energy-flux memory; not the absolute value, nor the
ordinary and the spin memory. Keep the default `l_max` (24): at
smaller values the even-l, m = 0 modes drift, and noise in the l ≥ 4 modes of the record enters J_E through |N|².

The displacement memory is in h itself, and the news gives an independent prediction of it: the energy-flux term of
the BMS balance law for the strain (Mitman et al. 2021, arXiv:2011.01309, eqs. 13–15a),

J_E,lm(u) = (1/√((l − 1) l (l + 1) (l + 2))) ∫ du ∮ |N|² Ȳ_lm dΩ,

the spin-0 projection of |N|², integrated in u from the output's first time. `roemer cce` writes it for every mode up
to `--l-out` (the series `memory`; |N|² is formed on a grid on which the projection is exact for the modes written).
The balance law says h = J_E + the terms of the angular-momentum flux and of the frame, which are small for the
growth of h₂₀ across a merger: for the reference SXS:BBH_ExtCCE:0001 the growths agree within 1.1 %.

After the extraction `roemer cce` prints, and stores as attributes, three growths over the window [−50, +80] M about
the peak of |N₂₂| (each the mean over [+70, +80] M minus the mean over [−50, −40] M of the linear interpolant):

| Attribute | Meaning |
|---|---|
| `memory.dh20` | Δh₂₀, the memory in the strain |
| `memory.d_int_news20` | Δ∫N₂₀ du: equal to Δh₂₀ if strain and news are consistent (N = ∂_u h mode by mode) |
| `memory.d_je20` | ΔJ_E,₂₀, the balance law's prediction from the news of every mode written (`--l-out`); on R1 the noise in l > 4 lowers it by 2 to 4 % |
| `memory.strain_against_news` | (Δh₂₀ − Δ∫N₂₀ du)/Δh₂₀ |
| `memory.balance_residual` | (Δh₂₀ − ΔJ_E,₂₀)/ΔJ_E,₂₀ |
| `memory.news_peak`, `memory.mass` | the window's origin and unit |

If the output does not cover the window, the series is written and the report is left out. The memory's absolute
value is not given: a run that starts late misses the memory built up before (and the strain's constant is set by the
BMS frame of the first hypersurface); its growth across the window is what the report measures.

## Conventions

The modes are those of spin-weighted spherical harmonics of spin weight −2 (Goldberg et al., the convention of
`waves`). The strain is h = h₊ − i h× times the Bondi radius at null infinity, the news is N = ∂_u h, and in the
linear regime Ψ₄ = −∂²_u h. These are the conventions of the SpECTRE characteristic code and of the SXS catalogue's
CCE waveforms, so the two compare directly. The test with the Teukolsky wave fixes them: for its outgoing ℓ = 2,
m = 0 wave, h = ¾ sin²θ F⁽⁴⁾(u) and Ψ₄ = −¾ sin²θ F⁽⁶⁾(u).

Against the `waves` observer: its Ψ₄ has the same sign as this Ψ₄ (in the test through the Z4c code, r Ψ₄ of
`waves` at r = 4 and Ψ₄ of CCE correlate at +0.98 in the (2,0) mode), but `roemer waves` defines its strain as
∬Ψ₄ dt dt, which is −h in the convention here.

The memory is in the strain: CCE gives h itself (no integration of Ψ₄ twice in time), so the slowly growing m = 0
modes, h₂₀ above all, keep the memory that fixed-frequency integration of Ψ₄ filters out.

The time coordinate u of the output starts at the Cauchy time of the first hypersurface; the BMS frame is the one
of the first hypersurface (the angular coordinates are those of the Cauchy evolution there). Comparing with
another code's waveform therefore needs the usual time and phase alignment (and, for precise work, a BMS frame
fixing).

## The method

Roemer follows the regularity-preserving formulation of Moxon, Scheel & Teukolsky (Phys. Rev. D 102, 044052, 2020;
arXiv:2007.01339) as implemented and tested in SpECTRE (Moxon et al., Phys. Rev. D 107, 064013, 2023;
arXiv:2110.08635):

- **Worldtube to Bondi-like boundary values**: the null generator l^a = (n^a + s^a)/(α − γ_ij β^i s^j), null
  coordinates with affine parameter, the areal radius and the spin-weighted scalars β, U, Q, W, J, ∂_r J and ∂_u J
  (Bishop et al. 1998; Barkett et al. 2019, arXiv:1910.09677, Sec. II).
- **The partially flat gauge**: the angular coordinates are evolved so that they stay asymptotically inertial
  (∂_u x^A = −U⁽⁰⁾ᴬ ∂_A x^A), and the boundary values are transformed with the spin-weighted Jacobians and the conformal
  factor ω. This keeps the solution free of the pure-gauge logarithms that spoil spectral convergence in a general
  Bondi-like gauge, and gives h, N and Ψ₄ in simple closed forms.
- **The hierarchy**: β, Q, U, W, H are integrated along each ray from the worldtube to null infinity at every step;
  only J is evolved in time (∂_u J = H).
- **Numerics**: spin-weighted spherical harmonics on a Gauss–Legendre × equiangular grid (l_max + 1 rings of 2l_max + 2
  points), angular derivatives spectrally (ð, ð̄ as multipliers on the modes), the compactified radius
  y = 1 − 2R/r on Legendre–Gauss–Lobatto points, the radial equations by collocation, the classical Runge–Kutta
  scheme in time, and SpECTRE's filters (modes above l_max − 2 removed from H and from J, an exponential filter on the
  top radial mode).
- **Values at null infinity**: h = J̄⁽¹⁾ + ð̄ð̄ů with the inertial time ů integrated from ∂_û ů = e^{2β}, and
  N = e^{−2β}(∂_û J̄⁽¹⁾ + ð̄ð̄ e^{2β}) from the same point values of e^{2β}, so that N = ∂_ů h holds on
  the grid (not only in the continuum) and h₂₀ and ∫N₂₀ du agree.
- **Resolution**: the evolution needs angular room above the record's modes. Nonlinear products of the gauge fields
  (the angular coordinates, the conformal factor, e^{2β}) reach beyond the record's l, and where they meet the filter's
  edge they grow. On an analytic worldtube with a slowly deformed, non-round shape (pure gauge: no news) this grows
  spurious news at l = l_filter that spreads to the low modes; on the R1 binary's record (l ≤ 16) at l_max 16 it showed
  as a slow drift of h₄₀ and h₆₀ (h₆₀ −0.17 over 250 M at r = 30) and a memory 5 % short. At the default l_max 24
  the drift is gone and the memory converged (0.2 % from l_max 28); on strongly non-round worldtubes the growth
  still comes, later. Check a result by repeating it at a higher l_max.
- **First hypersurface**: J = A(1 − y) + B(1 − y)³ matched to J and ∂_r J at the worldtube (SpECTRE's default).
  Like every CCE code, the result carries a transient from this choice over roughly the first light-crossing times;
  discard the beginning of the waveform as you would the junk radiation of the Cauchy run.

Why this scheme: spectral in angle because the worldtube data and the waves are smooth on the sphere (exponential
convergence, exact ð operators, and the angular coordinate transformation of the partially flat gauge needs spectral
interpolation); a compactified radial grid because it reaches null infinity in a finite domain; and the partially
flat gauge because without it spectral radial convergence is lost to logarithms. The finite-difference schemes of
PITTNull (Bishop et al. 1997; Reisswig et al. 2010) solve the same equations, but converge only algebraically and
need the inertial coordinates at null infinity reconstructed afterwards.

## Verification

Compared with the catalogue waveform SXS:BBH_ExtCCE:0001 (merger and ringdown of the R1 binary): in progress. It meets
every criterion, but the measure was changed after a first miss, with that result known. The tests of Barkett et al. 2019
with exact answers: passed. The memory: passed at the worldtube r = 30 only. Beside another code of the same method, SpECTRE, on the same recorded spheres: failed, because the sphere at r = 30 misses (at r = 50 the two agree). Results and criteria:
[Waves and null infinity](https://numericalsolution.com/verification/waves.html). The tests are in
`solver/src/cce/tests.rs` (`cargo test --release -p roemer-core cce::`).
