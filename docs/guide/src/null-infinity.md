# Waveforms at null infinity: Cauchy-characteristic extraction

The `waves` observer measures Ψ₄ on spheres at finite radius and extrapolates in 1/r. That works well for the
dominant modes, but it assumes things about the gauge far out, and it loses the slowly growing parts of the strain
(the memory). Cauchy-characteristic extraction (CCE) avoids both: it takes the metric on one sphere, the
*worldtube*, and solves Einstein's equations again on outgoing null cones from that sphere out to future null
infinity, where the waveform is defined without ambiguity (up to the BMS freedom). Roemer does this in two steps.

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
# centre = [0.0, 0.0, 0.0]   # default: [grid] centre
```

The observer works on refinement boxes of vacuum spacetime (black holes, the fundamental fields) and of stars. It
takes the finest level that has one box holding the whole sphere with the margin of its stencils, interpolates
γ_ij, α, β^i and their gradients to a Gauss–Legendre grid on the sphere, and writes the spherical-harmonic
coefficients of twenty functions per sample: γ_ij, ∂_r γ_ij, β^i, ∂_r β^i, α and ∂_r α. Time derivatives are not
recorded: `roemer cce` interpolates the coefficients in time (an 8-point Lagrange polynomial) and differentiates
that polynomial, so any gauge and any formulation can supply data. Sample often enough to resolve the waves in
time: `every` at most about a tenth of the shortest period you care about.

Choose a radius that is outside the strong field and well inside the outer boundary, with a few cells of margin
on the level that holds it. Larger is not always better: the level holding a large sphere is coarse. For the R1
binary (outer boundary at 80 M), radii of 30–50 M on levels 0–1 are reasonable; record two radii (two observers)
to check that the result does not depend on the choice.

## Running the extraction

```
roemer cce RUN.h5 [--series NAME] [--radius R] [--l-max 20] [--radial 12] [--dt 0.2]
                  [--t-start T] [--t-end T] [--l-out 8] [--mass M] [--out FILE.h5]
roemer cce memory CCE.h5 [--mass M] [--out FILE.h5]
```

| Option | Meaning |
|---|---|
| `--series` | The observer's series: `cce_worldtube`, or `cce_worldtube_N` when the run has several observers (N = the observer's place in the run file). Without it the file's single worldtube series is taken; of several, the one recorded at `--radius`; otherwise the command lists them with their radii |
| `--radius` | The worldtube radius; read from the file's attribute `<series>.radius` when not given (and, without `--series`, it picks the series recorded at that radius) |
| `--l-max` | Angular resolution of the characteristic evolution (spin-weighted harmonics up to l_max; default 20). Keep it above the record's l_max: a record of l_max 16 evolved at l_max 16 drifts in the even-l, m = 0 strain (see "Resolution" below) |
| `--radial` | Gauss–Lobatto points from the worldtube to null infinity |
| `--dt` | Time step (classical 4th-order Runge–Kutta), also the spacing of the output |
| `--t-start`, `--t-end` | The retarded times evolved (default: the whole record). The evolution starts at the first recorded sample at or after `--t-start`, and the first hypersurface is set there as it is at the record's start; a later start lets the Cauchy run's junk radiation and the gauge's first adjustment pass the worldtube first (see the transient under "First hypersurface") |
| `--l-out` | Modes written, 2 ≤ l ≤ l_out |
| `--mass` | The mass that sets the unit of the memory report's window ([−50, +80] M about the news peak; default 1) |
| `--out` | Output file (default `RUN_cce.h5`, or `RUN_cce_N.h5` for the series `cce_worldtube_N`) |

The output has four series, `strain`, `news`, `psi4` and `memory` (the energy-flux memory J_E, below), each with the
column `u` (the asymptotically inertial retarded time) and `l{l}m{m}_re`, `l{l}m{m}_im` for every mode, and the
balance-law report as attributes `memory.*`. `roemer cce memory CCE.h5` computes the memory and the report from an
existing output (with `--out`, it writes the output with the series `memory` added).

CCE is post-processing on the processor: each null hypersurface holds a few hundred angular points times a dozen
radial ones, so a binary's worth of data takes minutes. No GPU is needed or used.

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

## The memory and the balance law

*Experimental, not validated:* on the R1 binary the balance-law report misses its marks (the energy-flux balance law by 17 % at r = 30; the energy-flux memory 0.950 of SXS:BBH_ExtCCE:0001 at r = 50, mark 0.95); that judgement used l_max 16, at which the even-l, m = 0 modes drift (an under-resolution of the characteristic grid, six to thirty times smaller at the default l_max 20 at r = 30; at r = 50 a drift of h₄₀ with the symmetry of the Cartesian boxes remains, in the record). The R1 record also carries Cauchy noise at ω ≈ 1.1 in every mode with l ≥ 4, which arrives as spurious news of order 1e-2 in l ≥ 6 and enters J_E through |N|². Results: `studies/orbiting-binary/results/memory/`.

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
| `memory.d_je20` | ΔJ_E,₂₀, the balance law's prediction from the news of every mode |
| `memory.strain_against_news` | (Δh₂₀ − Δ∫N₂₀ du)/Δh₂₀ |
| `memory.balance_residual` | (Δh₂₀ − ΔJ_E,₂₀)/ΔJ_E,₂₀ |
| `memory.news_peak`, `memory.mass` | the window's origin and unit |

If the output does not cover the window, the series is written and the report is left out. The memory's absolute
value is not given: a run that starts late misses the memory built up before (and the strain's constant is set by the
BMS frame of the first hypersurface); its growth across the window is what the report measures.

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
- **Numerics**: spin-weighted spherical harmonics on a Gauss–Legendre × equiangular grid (l_max + 1 rings of 2l_max + 1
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
  as a slow drift of h₄₀ and h₆₀ (h₆₀ −0.17 over 250 M at r = 30). l_max 20 reduces both by fifty to seventy times on
  the analytic case and the binary's drift by six times or more; on strongly non-round worldtubes the growth still
  comes later. Check a result by repeating it at a higher l_max.
- **First hypersurface**: J = A(1 − y) + B(1 − y)³ matched to J and ∂_r J at the worldtube (SpECTRE's default).
  Like every CCE code, the result carries a transient from this choice over roughly the first light-crossing times;
  discard the beginning of the waveform as you would the junk radiation of the Cauchy run.

Why this scheme: spectral in angle because the worldtube data and the waves are smooth on the sphere (exponential
convergence, exact ð operators, and the angular coordinate transformation of the partially flat gauge needs spectral
interpolation); a compactified radial grid because it reaches null infinity in a finite domain; and the partially
flat gauge because without it spectral radial convergence is lost to logarithms. The finite-difference schemes of
PITTNull (Bishop et al. 1997; Reisswig et al. 2010) solve the same equations, but converge only algebraically and
need the inertial coordinates at null infinity reconstructed afterwards.

## What the tests show

| Test | Known answer | Result |
|---|---|---|
| Teukolsky wave, exact worldtube (Barkett et al. VI B: r = 5, τ = 1) | h = ¾ sin²θ F⁽⁴⁾(u) | ΔN = 1.6e-5, 1.6e-7 at α = 1e-3, 1e-4: ∝ α² (the nonlinear terms the linear solution lacks), as their Fig. 4; at α = 1e-6, 4th order in the time step |
| Linearized Bondi–Sachs, ℓ = 2, 3 (Barkett et al. VI A) | h = conj(lim r J) | Δh relative 2e-5 (α = 1e-4), 6e-7 (α = 1e-6): ∝ α² |
| Rotating Schwarzschild (Barkett et al. VI C) | no radiation | h 1.4e-9, N 7e-11, Ψ₄ 3e-11 at du = 0.05; 4th order in du, independent of l_max |
| Teukolsky wave through the Z4c code and CCE | h = ¾ sin²θ F⁽⁴⁾(u) | 2.2 % at spacing 0.25, 0.20 % at 0.125 (worldtube r = 4): order 3.5 (strain), 3.9 (Ψ₄) |
| Puncture worldtube (M = 0.5, r = 6) | Bondi radius = areal radius r(1 + M/2r)² | 1.6e-5 → 1.4e-6 as the spacing halves |
| Bouncing black hole (Moxon et al. 2023 Sec. V; A = 2, R = 20, P = 40, three periods) | no news | max \|N\| 2.0e-6 |
| Schwarzschild 0.5M off the worldtube's centre (R = 10M) | h settles | \|h\| changes 0.09 % over [80, 100] M |
| Strain against news at every point of null infinity, black hole off-centre in rotating coordinates | N = ∂_ů h | max mode of N − ∂_ů h (l ≤ 6) 1.7e-8 of \|N\| 0.12 |
| Angular derivatives at constant Bondi radius, F = r⁻ⁿ g with an angle-dependent worldtube radius | ð…F = r⁻ⁿ ð…g | 1e-12 relative (spin 0 and 2, first and second derivatives) |
| Energy-flux memory of a constant news N = c ₋₂Y₂₂ | J_E,₂₀ = \|c\|² (4/7)√(5/16π) u/√24, J_E,₄₀ = \|c\|² u/(84√π √360) | 1e-14 |
| Balance law on an excerpt of SXS:BBH_ExtCCE:0001 (Lev5, R0292; l ≤ 8) | ΔJ_E,₂₀ = 0.06234, residual −1.1 % (from the full reference) | 0.062405, −1.12 % about the strain peak; 0.062008, −1.21 % about the news peak |

## The comparison with the catalogue

The R1 binary (`studies/orbiting-binary/runs/binary_r1.toml`) is compared with two worldtubes, r = 30 (level 1,
spacing 1) and r = 50 (level 0, spacing 2), `every = 0.5`, `l_max = 16`, against the SpECTRE CCE waveform of the
equal-mass non-spinning SXS simulation SXS:BBH_ExtCCE:0001 (Lev5, worldtube R = 292). The two binaries start
differently (Bowen–York at separation 6.5 against conformal-thin-sandwich data at 16 M with 20.8 orbits), so only
merger and ringdown are compared, over [−50, +80] M about the (2,2) peak after time and phase alignment. The
criterion was fixed before the run: `context_ai_assisted_development/08_documentation/plan_cce_gate.md`.

The slow, non-oscillating part of the strain depends on the BMS frame, and the reference carries a constant offset
of its own in h₂₂. The (2,2) strain is therefore compared as rebuilt from each side's news by fixed-frequency
integration with the same cut-off. On these data that measure was known before the run, so it is not a blind
test; the memory (on the raw h₂₀) and the full window are.

Results with the current code (extracted again from the same record after the strain/news consistency fix):

| Test | r = 30 | r = 50 | Result |
|---|---|---|---|
| (2,2) strain rebuilt from the news, mismatch (pass ≤ 1.0e-2) | 6.6e-4 | 2.0e-4 | pass |
| (2,2) news, mismatch (pass ≤ 1.0e-2) | 8.9e-5 | 1.4e-4 | pass |
| the two worldtubes against each other (pass ≤ 1.8e-3) | 2.2e-4 | | pass |
| ringdown ω, γ against the reference (pass within 2 %, 10 %) | −0.06 %, −5.0 % | −0.22 %, −3.8 % | pass |
| memory: growth of h₂₀ across the merger, ratio to the reference's (pass 0.8–1.2) | 0.89 | 0.98 | pass |

Details: `studies/orbiting-binary/results/cce/stageA/README.md` (the gate as first judged) and
`studies/orbiting-binary/results/memory/cce_gate_recheck.json` (these numbers).

Diagnostic options of `roemer cce` (for checks, not routine use): `--l-filter L` (default l_max − 2), `--l-record L`
(the recorded modes used, default l ≤ l_filter: modes the filtered evolution cannot follow spoil the memory), `--n-phi N`
(points per ring of the angular grid, default 2 l_max + 2: an even number keeps the parity of m exact for data with
that symmetry; an odd number lets aliasing seed odd m from even-m data). Check the odd-m content where the
configuration's symmetry says it vanishes.

The tests are in `solver/src/cce/tests.rs`; the numbers of the last test run are in the changelog.
