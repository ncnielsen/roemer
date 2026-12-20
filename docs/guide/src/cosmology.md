# Cosmology: radiation, curvature perturbations and their gravitational waves

*Since release 0.11 (roadmap 7g), on the processor and on the GPU (kernels for NVIDIA and AMD), equal bit for bit (the FLRW
exterior on the processor only). Not yet run on an AMD card. See the [known limitations](validation.md#known-limitations-of-release-011).*

Large primordial curvature perturbations make gravitational waves when they re-enter the Hubble horizon during
radiation domination: the *scalar-induced* gravitational waves. The standard calculation treats the perturbations
linearly and the waves at second order. Ning, Zeng, Cai and Wang (2026) computed them for the first time in full
general relativity, with numerical relativity on a periodic box (Letter arXiv:2612.13329, companion
arXiv:2612.13345). This chapter describes what Roemer has for the same calculation: the radiation fluid, the
cosmological gauge, the random initial data and the spectrum. Equation numbers refer to those papers (SM: the
Letter's Supplemental Material).

## The universe in the box

A cosmological run evolves the Einstein equations (BSSN by default, the papers' choice; Z4c, CCZ4 and Z4cc also
work) coupled to a perfect fluid with p = ρ/3 on a periodic cube of side L. There is no rest-mass density: the
fluid's evolved variables are the densitized energy and momentum (Ẽ, S̃_i) = √γ (E, S_i), with E = (ρ + p)W² − p,
S_i = (ρ + p)W² v_i (SM Eq. S5), in flux-conservative form with the fluxes and geometric sources of SM Eqs. S8–S9.
Because the equation of state is linear, the primitive variables follow without iteration (SM Eqs. S10–S11):

ρ = √(4E² − 3S²) − E,   v^i = γ^ij S_j/(E + p),   S² = γ^ij S_i S_j.

The numerics are the papers' (SM Eqs. S12–S13): WENO-Z5 reconstruction of (ρ, v^i) with the exponent p = 2 and
ε = 10⁻¹², the metric interpolated to the faces at fourth order, the HLLE flux with the relativistic acoustic
speeds (c_s = 1/√3), fourth-order differences for the spacetime and the sources, classical RK4, and no
Kreiss–Oliger dissipation unless you ask for it (it then acts on the spacetime only).

**The FLRW reference and the gauge.** The reference radiation-dominated universe has a_ref = H₀τ, ℋ_ref = 1/τ,
H_ref = 1/(H₀τ²), starting at τ_ini = 1/H₀ with a_ref = 1 (SM Eq. S17). The shift is zero and the lapse obeys the
conformal-time 1+log condition (Letter Eq. 2; companion Eq. 18)

∂_τ α = ℋ_ref α − μ_L a_ref α (K − K_ref),   K_ref = −3H_ref,

whose homogeneous solution is α = a_ref: the coordinate time is conformal time. The papers' baseline is μ_L = 4.
The time step is Δτ = min(C_CFL Δx, C_H/ℋ_ref) with C_CFL = 0.25 and C_H = 0.01 (SM Eq. S16): the second term
resolves the rapid early expansion: it keeps Δ ln a_ref = 0.01 per step until the grid limit takes over (at
τ = 0.3 in the papers' production run, about 2300 steps in all). Constraint damping and
dissipation make no assumption about K: with BSSN there is no damping at all, and Z4c's damping terms scale with
the lapse.

## Initial data

The curvature perturbation ζ(x) is a Gaussian random field with the lognormal spectrum (Letter Eq. 1)

𝒫_ζ(k) = A_ζ/(√(2π) σ) exp[−ln²(k/k⋆)/(2σ²)],   A_ζ = ∫𝒫_ζ d ln k,

in the convention of SM Eq. S14. On the lattice each Fourier mode n gets a complex Gaussian amplitude with
variance L³P_ζ(k), P_ζ = 2π²𝒫_ζ/k³, drawn from a generator seeded by the run's `seed` and the mode's wave vector
alone (SplitMix64 and Box–Muller); the other half of k-space is the complex conjugate, so ζ is real; the mean and
the Nyquist modes are zero. Two consequences: the same seed gives the same realization at every resolution (a
convergence study sees one field), and changing A_ζ scales one realization, as the papers' amplitude scans do. The
FFT is `rustfft`.

The geometry is the growing-mode long-wavelength solution in constant-mean-curvature slicing with normal threading
(Shibata & Sasaki 1999; Harada et al. 2015), in the BSSN form of Ning, Cai, Wang & Yoo 2026 (arXiv:2608.13206,
Eqs. 16–17): χ = e^{−2ζ}(1 + f/(2H₀²)), γ̃_ij = δ_ij − p_ij/(3H₀²), K = −3H₀, Ã_ij = p_ij/(3H₀),
α = 1 − f/(2H₀²), with f and p_ij built from the first and second derivatives of ζ (taken spectrally). The fluid
then comes from the constraints: E = (R + K² − K_ijK^ij)/16π and S_i = (D_jK^j_i − D_iK)/8π with the evolution's
fourth-order differences, so the initial data satisfy both constraints to round-off. The papers choose H₀/k⋆ = 5.

## The gravitational-wave spectrum

The spectrum is extracted as the Letter does (Eqs. 3–4, SM Eqs. S21–S30). The proper volume defines a scale factor
a_V = (V/L³)^{1/3} and volume averages ⟨X⟩_V; the expansion rate in the volume's time is
H_V = −⟨αK⟩_V/(3⟨α⟩_V). The metric perturbation q_ij = γ_ij/a_V² − δ_ij gives

D_ij = ∂_τ q_ij/⟨α⟩_V,   ∂_τ q_ij = [−2αK_ij − 2𝓗_V γ_ij]/a_V²,   𝓗_V = −⟨αK⟩_V/3,

whose Fourier transform is projected onto its transverse-traceless part with the lattice momentum of the
fourth-order derivative, k_L = [8 sin(kΔx) − sin(2kΔx)]/(6Δx), and averaged over shells:

Ω_GW(k) = k³/(24π² L³ H_V²) ∫dΩ_k/(4π) Σ_ij |D̂^TT_ij(k)|².

Shell m holds the modes with round(|n|) = m, at k = 2πm/L, up to N/2. The observer also writes the variant of the
companion paper (Eq. 42), which projects D^Ã_ij = −2Ã_ij instead. For comparison, `cosmology::second_order` evolves
the papers' realization-matched second-order reference (SM Eqs. S18–S20: the linear Φ and the induced tensor h_ij
on the FLRW background, Φ = 2ζ/3 initially) on the same lattice with the same steps, and its spectrum uses h′_ij/a_ref
and H_ref.

## A run file

```toml
format = 3
[grid]
points = 256
spacing = 0.02454369260617026  # Δx = L/N with L = 2π
boundary = "periodic"
[initial_data]
kind = "curvature_perturbation" # "curvature_bump": a compact ζ; "flrw": the homogeneous universe (only h0)
h0 = 100.0
a_zeta = 1e-6
sigma = 0.05
k_star = 20.0
seed = 1
[cosmology]                     # optional: μ_L, C_H, the exterior
mu_l = 4.0
hubble_courant = 0.01
[evolution]
t_end = 6.283185307179586      # final τ: k⋆τ = 40π, the papers' final epoch
dissipation = 0.0
formulation = "bssn"
[device]
kind = "gpu"
[[observe]]
kind = "gw_spectrum"
every = 0.628
[[observe]]
kind = "flrw"
every = 0.1
[[observe]]
kind = "constraints"
every = 0.1
```

The pieces are entries of the registry like any other (`roemer extensions` lists them under `roemer`): the
initial-data kinds `curvature_perturbation`, `curvature_bump` and `flrw`, the table `[cosmology]` and the observers
`gw_spectrum` and `flrw`; the built-in observers `constraints` and `fields` are measured on the periodic box. They run on the system
`cosmology` of the one run loop, with its checkpoints (resumed on either device) and output. The lapse and the shift
are the cosmological ones, so `[gauge]` takes no `lapse`, `shift` or `eta`; there is no `[fluid]` table.
`[evolution] dissipation` defaults to 0.1 as in every run file: the papers use none, so write 0.
The keys are in the [run-file reference](run-files.md#cosmology). `roemer check` prints the box, the number of
steps and the memory. The observers write:

- `gw_spectrum`: series `gw_spectrum` and `gw_spectrum_at` with columns `t`, `a_V`, `H_V`, `omega_1` … `omega_{N/2}`
  (Ω_GW in shell m), and `gw_spectrum_k` with the shells' wave numbers.
- `flrw`: `t`, `a_V`, `H_V`, `alpha_V`, `rho_V` (the volume average of ρ), and the reference's `a_ref`, `H_ref`,
  `rho_ref`.
- `constraints`: `t`, `H_l2`, `M_l2`, the norms of SM Eq. S32 (‖M‖ with δ^ij).
- `fields` (*since 0.12*): 3D data or a plane for films, with the keys and files of the
  [`fields` observer](outputs.md#3d-output-and-films-the-fields-observer) and fields of its own: `delta`, the density
  contrast ρ/⟨ρ⟩_V − 1; `hTT_xx`, `hTT_xy`, `hTT_xz`, `hTT_yy`, `hTT_yz`, `hTT_zz`, the transverse-traceless part of
  γ_ij/a_V² − δ_ij, projected as the spectrum's rate is (SM Eqs. S27 and S28); `rho`, `alpha`, `chi` and `K`. The default
  is `["delta", "hTT_xy"]`. The plane passes through the box's centre unless `plane_at` is given. The wave's projection
  takes six Fourier transforms of the whole box per output, also for a plane. At second order the tensor part depends
  on the slicing, so the picture shows the waves in the run's gauge. The run
  file `studies/scalar-induced-gw/runs/sigw_n256_a1e-3_film.toml` writes 200 planes.

**Cost.** One RK4 step updates 26 values per point. On the GPU the box is padded with three ghost layers (the
periodic boundary) and needs 872 bytes per padded point: 256³ takes 15.7 GB (an RTX 4090 holds it), the papers'
512³ takes 121 GB, more than an H100's 80 GB; an H200 (141 GB) holds it. The papers' production runs take about
2300 steps at 512³.

## Checks

- The recovery inverts the conserved variables to round-off (10⁻¹⁴) for speeds up to 0.99.
- The homogeneous universe follows a = a_ref, α = a, K = K_ref and ρ ∝ a⁻⁴ from a = 1 to 100 to 1.4 × 10⁻⁵ (BSSN; 3 × 10⁻⁶ Z4c) at C_H = 0.01, with
  the error falling at fourth order in C_H (BSSN and Z4c).
- A linear sound wave on a periodic line converges at fourth order (orders 4.96 and 3.86 between 16, 32 and 64
  points).
- The TT projector keeps a transverse-traceless lattice wave whole and removes its longitudinal and trace parts to
  round-off; Ω_GW of a plane wave is the analytic value to 10⁻¹⁵.
- The initial data satisfy the Hamiltonian and momentum constraints to round-off.
- The papers' Fig. 1 comparison at reduced size (test `sigw_matches_second_order`, 32³, k⋆L/2π = 2, A_ζ = 10⁻⁴,
  to k⋆τ = 40π): full GR and the realization-matched second-order reference have the same spectral shape and peak,
  the metric and Ã_ij estimators agree to 1 %, and full GR lies 22 % above second order in peak height and
  integrated power. That excess is truncation error of the full-GR run, not physics and not a normalization
  (test `sigw_excess_is_truncation`, diagnostics `sigw_excess_diagnostics`; R_p − 1 of the metric estimator):

  | box k⋆L/2π | grid | k⋆Δx | A_ζ | k⋆τ = 5π | 10π | 20π |
  |---|---|---|---|---|---|---|
  | 1 | 16³ | 0.39 | 10⁻⁴ | 23.5 % | 21.7 % | 21.8 % |
  | 1 | 24³ | 0.26 | 10⁻⁴ | 7.0 % | 9.0 % | 10.8 % |
  | 1 | 32³ | 0.20 | 10⁻⁴ | 1.1 % | 4.2 % | 6.4 % |
  | 1 | 16³ | 0.39 | 2.5 × 10⁻⁵ / 4 × 10⁻⁴ / 1.6 × 10⁻³ | 23.9 / 21.7 / 14.8 % | 21.6 / 21.9 / 21.9 % | – / 27.4 / 47.6 % |
  | 2 | 32³ | 0.39 | 10⁻⁴ | 13.0 % | 5.4 % | 11.8 % (40π: 22.8 %) |
  | 2 | 32³ | 0.39 | 5 × 10⁻⁵ | 12.7 % | 6.1 % | 11.7 % (40π: 23.8 %) |
  | 2 | 32³ | 0.39 | 2.5 × 10⁻⁵ | 12.5 % | 6.4 % | 11.6 % (40π: 24.4 %) |
  | 2 | 48³ | 0.26 | 10⁻⁴ | 5.9 % | 1.7 % | 5.5 % |

  It falls at about second order in Δx while the second-order reference changes by less than 1 % (its peak 16³ → 32³:
  0.5 %), it is of the same size in both boxes at the same k⋆Δx, and at A_ζ ≤ 10⁻⁴ it does not depend on A_ζ (a leak
  of the linear scalar modes would grow with 1/A_ζ, a normalization error would not fall with Δx; at 40π the three
  amplitudes of the test's box differ by 1.6 points, in proportion to A_ζ: a non-linear correction of about −2 % at
  10⁻⁴). Above, a part growing with A_ζ appears at late times (16³, k⋆τ = 20π: 21.8, 27.4 and 47.6 % at 10⁻⁴, 4 × 10⁻⁴
  and 1.6 × 10⁻³, increments in the ratio of the amplitudes): the onset of the non-linear corrections, which the
  papers see from A_ζ ∼ 10⁻³. Its source is the fluid scheme, the papers' own (SM Eqs. S12–S13): WENO-Z5 reconstructs
  face values from point values with the finite-volume formula and the update takes the plain difference of the face
  fluxes; for the linear part of the fluxes the two O(Δx²) errors cancel (the sound wave converges at fourth order),
  for the quadratic part, the fluid's velocity stress that sources the waves, they do not. A trial on the processor
  with point values at the faces (the reconstruction plus Δx²q″/24) and the fourth-order staggered difference
  [27(F_{i+½} − F_{i−½}) − (F_{i+3/2} − F_{i−3/2})]/(24Δx) gave −4.9 % and −2.6 % at 16³ and 24³ (k⋆L/2π = 1, k⋆τ =
  10π) instead of +21.7 % and +9.0 %, and a momentum constraint 100 times smaller; it is not adopted, since Roemer
  reproduces the papers' scheme (and the GPU would need a fourth ghost layer). In these small boxes the peak bin holds
  a few discrete pairs of scalar modes, so the ratio at one instant also moves with the waves' phase (5π to 40π
  above); how large the papers' 512³ excess is at their peak cannot be read off them. At this size A_ζ = 10⁻⁶ cannot
  be tested: the linear scalar modes leak into the TT projection on the lattice (the evolution's diagonal second
  derivatives are not the products of first derivatives the projector assumes), with power relative to the induced
  waves of about (k⋆Δx)⁸/(324 A_ζ): 30 at 32³ with k⋆L/2π = 4 and A_ζ = 10⁻⁶, 4 % at the papers' 512³.
- GPU tests GF31 (periodic Z4c in vacuum with the moving-puncture gauge), GF32 (the radiation universe) and GF33 (a
  cosmological run file through the run loop, also stopped on the GPU and resumed on the processor): every value
  equal to the processor's.

## Beyond the periodic box: the FLRW exterior

A periodic box is a universe of copies: a perturbation sees its images, and the box's mean expansion responds to
its contents. For a localized perturbation (an overdensity that may collapse, say) the natural setting is a region
surrounded by the homogeneous universe. `[cosmology] exterior = "flrw"` gives the simplest form of that: the
outer three layers of points on every face (the reach of every stencil: the fourth-order differences, the upwind
advection, Kreiss–Oliger and WENO-Z5 with its flux difference) are set to the exact radiation background at every
Runge–Kutta stage (α = a = H₀τ, χ = a⁻², γ̃ = δ, K̂ = K_ref, Ã = Θ = Γ̃ = β = 0, Ẽ = a³ρ_ref, S̃ = 0). No interior point
then reads across the box. It is a Dirichlet condition: the solution is that of the infinite universe until the
perturbation's signals reach the layers (the coordinate light speed is 1 in conformal time; the lapse's gauge
speed √(μ_L a α) is about 2 at the start), after which they reflect, so a run must end before that. The kind
`curvature_bump` (ζ = A exp(−r²/2w²) about the box's centre, in the same long-wavelength geometry with the fluid
from the constraints) is the initial data it is meant for. It runs on the processor (the GPU refuses it for now).
It is experimental: test K3 below measures it, and its error is set by how far the true solution at the layers
is from the background, so the box must be large enough that the perturbation's influence there stays negligible
over the run; that has not yet been shown at a useful size.

A boundary that lets the perturbation leave (a radiative condition about the expanding background, as a Sommerfeld
condition is about flat space) or a matched exterior (an FLRW region joined to a refined interior) needs an outgoing
condition for the fluid and for the spacetime about a time-dependent background; that waits for a study that needs
long runs of an isolated perturbation.

## Convergence (decision D26)

Each module is checked on cheap problems with known answers (tests in `cosmology::convergence` and
`cosmology::tests`, the measured orders printed):

| test | problem, exact answer | resolutions | error | measured order | expected |
|---|---|---|---|---|---|
| K1 | the radiation universe through a run file and the run loop: a = H₀τ (a ∝ t^{1/2} in cosmic time t = H₀τ²/2), H = 1/(2t), ρ ∝ a⁻⁴, from a = 1 to 3 | Δx = 0.1, 0.05, 0.025 (Δτ = Δx/4) | max \|a_V/a − 1\|: 6.3e-8, 3.9e-9, 2.5e-10; \|H_V/H − 1\|: 1.0e-7, 6.5e-9, 4.1e-10; \|ρ_V/ρ − 1\|: 2.5e-7, 1.6e-8, 9.9e-10 | 3.99, 4.00; 3.98, 3.99; 3.99, 4.00 | 4 (RK4: the box is homogeneous, its size does not matter) |
| K2 | a linear tensor mode on that universe, h₊ = ε j₀(kτ) cos kx (the radiation-era solution of h″ + 2ℋh′ + k²h = 0), ε = 10⁻⁶, kτ from 7.9 to 14.1 | N = 10, 14, 20 (and 12, 24) | max \|h₊ − ε j₀ cos kx\|/ε: 3.1e-4, 8.4e-5, 2.0e-5 (1.5e-4, 9.8e-6) | 3.91, 3.98 (3.97) | 4 |
| C2 | the radiation universe from a = 1 to 100 with the papers' Hubble-limited step | C_H = 0.01, 0.005 | \|ρa⁴/ρ₀ − 1\| 1.4e-5, 8.7e-7 (BSSN) | 3.99 (BSSN and Z4c) | 4 |
| C3 | a linear sound wave in the radiation fluid (flat space) | N = 16, 32, 64 | 2.8e-4, 8.8e-6, 6.1e-7 | 4.96, 3.86 | 4 |
| K4 | the linear scalar (density) mode in the radiation era, the gauge-invariant Bardeen potential Ψ = 3Ψ_P (sin x − x cos x)/x³, x = kτ/√3 (Piattella, *Lecture Notes in Cosmology*, Eq. 10.69), Ψ_P = 10⁻⁶, x from 1.81 to 10.9; data in Newtonian gauge on the first slice, Ψ = ψ + ℋE′ measured in the code's zero-shift gauge | N = 12, 16, 24, 32, 48 | max \|Ψ − closed form\|/Ψ_P: 2.85e-3, 9.54e-4, 2.45e-4, 1.09e-4, 4.12e-5 | **3.81, 3.35, 2.80, 2.41: second order** (ignored test; see below) | 4 |

**K4 found the fluid–gravity coupling converging at second order; corrected in 0.11.** K1, K2, C2 and C3 never perturb the metric
inside the fluid's flux; K4 does, and the error, though it converges to the closed form, falls at second order. The
fluid's flux difference is in the conservative (Shu–Osher) form: WENO reconstructs (ρ, v^i) at the faces as if the
point values were cell averages, but χ, γ̃_ij, α, β^i are interpolated to the faces as point values,
(−u₋₁ + 9u₀ + 9u₁ − u₂)/16. The difference of point-interpolated face values over Δx is g′ + (Δx²/24)g‴: a
second-order error in every term where the metric's perturbation enters the flux (p̄ ∂_i δ(α√γ) and the like). With
the Shu–Osher-consistent face value (−u₋₁ + 7u₀ + 7u₁ − u₂)/12, whose flux difference is the fourth-order centred
derivative, K4 converges at fourth order: orders 4.13, 4.13 (N = 12, 16, 24)
and 4.11, 4.00 (N = 24, 32, 48: 1.50e-4, 4.60e-5, 9.09e-6). Version 0.11 uses these face values, on the processor and the GPU; the errors in the table's row are those before the change.
The papers interpolate the metric to the faces "at fourth order" (SM Eqs. S12–S13, as read for this module), which does not say in which sense. The 22 % excess of the reduced-size
SIGW test over second order, which falls at about second order in Δx (`sigw_excess_is_truncation`), may be the same
error; not checked.

Dust (a ∝ t^{2/3}) is not tested: the fluid is p = ρ/3 only (see "Not yet").

The FLRW exterior is measured, not converged (K3): a compact ζ (A = 10⁻², w = 2Δx) in a 24³ box with the exterior
against the same ζ in a 48³ periodic box. The layers hold the background exactly, and the exterior's error (24 % of
the perturbation near the layers, 3.6 % in the central 10³ after 2Δx of conformal time) is 2.5 times the true
solution's departure from the background at the layers' places (9.5 %): in a box this small the perturbation's
gauge and fluid response reaches the layers at once. Isolation needs boxes several times the perturbation's size
over the run (128³ and more), not tested yet.

## Validation against the papers

The spectra of Fig. S2 of the Letter's Supplemental Material, full general relativity at N = 256 and k⋆τ = 40π, are
compared at both amplitudes shown there (run files `studies/scalar-induced-gw/runs/sigw_n256_a1e-6.toml` and
`sigw_n256_a1e-3.toml`, about an hour each on an RTX 4090). The criterion was fixed before the runs: the main peak in the
paper's shell, its height within the paper's own spread between N = 256 and 1024.

| A_ζ | peak Ω_GW/A_ζ² before | now | paper, N = 256 | difference | allowed | | paper, N = 1024 | difference |
|---|---|---|---|---|---|---|---|---|
| 10⁻⁶ | 2.863 | 2.572 | 2.853 | −9.9 % | 10.1 % | passed | 2.591 | −0.7 % |
| 10⁻³ | 2.471 | 2.239 | 2.490 | −10.1 % | 7.5 % | **missed** | 2.316 | −3.3 % |

The peak is at k/k⋆ = 1.15 as in the paper. "Before" is with the metric's point values at the faces (K4 above); those runs agreed with the paper's N = 256 curves to
+0.33 % and −0.75 % and passed. **With the corrected face values the run at 10⁻³ misses the criterion**, which compares with the paper's curve on the same coarse
grid. At 10⁻⁶ second-order theory for the same random field gives 2.613: the peak was 9.6 % above it and is now 1.6 % below. So the former agreement at
N = 256 was, at least at 10⁻⁶, agreement in the grid's error. At 10⁻³ there is no such independent value; the peak is 3.3 % below the paper's finest curve. The paper's random
realization is not published, and the papers' 512³ and 1024³ runs have not been repeated.

**The new criterion** (decided on 20 December 2026, before its runs) compares with the paper's finest curves, N = 1024, because the curves at
N = 256 carry an error of the grid that the corrected code no longer shares. The peak must be 2.591 within 10.1 % at
10⁻⁶ and 2.316 within 7.5 % at 10⁻³, in the paper's shell; the tolerances are unchanged. It is judged by new
runs at N = 256 with another random field (`sigw_n256_a1e-6_seed2.toml` and `sigw_n256_a1e-3_seed2.toml`), the seed chosen beforehand and tried
once. The runs in the table don't count for it, and their miss stays. The result is in the
[known limitations of release 0.11](validation.md#known-limitations-of-release-011).

## Not yet

Pictures: a cosmological run takes the observers `gw_spectrum`, `flrw` and `constraints` only, not `fields` (planned for 0.12). Refined grids for cosmology; dust and other equations of state (the fluid, its analytic recovery, the reference
a_ref = H₀τ and the GPU kernels are those of p = ρ/3, so a ∝ t^{2/3} cannot be tested yet); branching from a
checkpoint; the papers' other gauges (cosmic-time lapse, Gamma-driver shift) and the PBH
abundance estimate. The peak structure at k/k⋆ = n/√3 and the suppression at A_ζ ≳ 10⁻² need the production
resolution (256³ to 512³), on a GPU.
