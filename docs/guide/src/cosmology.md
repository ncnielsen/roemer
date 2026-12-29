# Cosmology: radiation, curvature perturbations and their gravitational waves

*Runs on the processor and on the GPU (kernels for NVIDIA and AMD), computationally equivalent, identical to the last bit (the FLRW
exterior on the processor only). See the [known limitations](validation.md#known-limitations-of-release-011).*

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

**The error of the time step.** The error of the scale factor goes as C_H⁴ and grows as a_ref²: with C_H = 0.01 it is 3.5·10⁻⁶ at a_ref = 100
and 1.4·10⁻⁴ at the 628 of the papers' runs, but with C_H = 0.1 it is 3 % at 100 and 54 % at 600. `roemer check`, and the run when it starts,
step one point of a homogeneous universe with the run's own time steps, and compare it with the exact solution. If the scale factor or the
Hubble rate is off by more than 10⁻³ at any time, they warn and name a `hubble_courant` that is good, and the output has the attribute `background_error`.
In a perturbed universe (A_ζ = 10⁻²) the proper-volume scale factor changed with the time step as this estimate says, to 1 %. It does not see the error of the grid
spacing, nor that of waves and sound, which `courant` limits.

**No largest scale factor.** The homogeneous χ is 1/a_ref². The smallest χ the evolution uses, for the spacetime and for the fluid, follows it: 10⁻⁶/a_ref², a millionth of
the background's ([outputs](outputs.md)). A homogeneous test universe grows to a_ref = 10⁴ with the scale factor right to 2.8·10⁻⁴ (`hubble_courant` = 0.003). What limits a long run is
the time step: with 0.01 its error passes 10⁻³ at a_ref of about 1700, and the warning above says so.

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
format = 4
defaults = "0.17"
system = "cosmology"
[grid]
points = 256
spacing = 0.02454369260617026  # Δx = L/N with L = 2π
[boundary]
kind = "periodic"
[initial_data]
kind = "curvature_perturbation" # "curvature_bump": a compact ζ; "flrw": the homogeneous universe (only h0)
h0 = 100.0
a_zeta = 1e-6
sigma = 0.05
k_star = 20.0
seed = 1
[gauge]
mu_l = 4.0                     # μ_L of the lapse (the default)
[evolution]
t_end = 6.283185307179586      # final τ: k⋆τ = 40π, the papers' final epoch
dissipation = 0.0
formulation = "bssn"
hubble_courant = 0.01          # C_H: the time step against the expansion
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
initial-data kinds `curvature_perturbation`, `curvature_bump` and `flrw`, and the observers
`gw_spectrum` and `flrw`; the built-in observers `constraints` and `fields` are measured on the periodic box. They run on the system
`cosmology` of the one run loop, with its checkpoints (resumed on either device) and output. The lapse and the shift
are the cosmological ones, so `[gauge]` takes only `mu_l`; there is no `[fluid]` table.
`[evolution] dissipation` defaults to 0.1 as in every run file: the papers use none, so write 0.
The keys are in the [run-file reference](run-files.md#cosmology). `roemer check` prints the box, the number of
steps and the memory. The observers write:

- `gw_spectrum`: series `gw_spectrum` and `gw_spectrum_at` with columns `t`, `a_V`, `H_V`, `omega_1` … `omega_{N/2}`
  (Ω_GW in shell m), and `gw_spectrum_k` with the shells' wave numbers.
- `flrw`: `t`, `a_V`, `H_V`, `alpha_V`, `rho_V` (the volume average of ρ), and the reference's `a_ref`, `H_ref`,
  `rho_ref`.
- `constraints`: `t`, `H_l2`, `M_l2`, the norms of SM Eq. S32 (‖M‖ with δ^ij).
- `fields`: 3D data or a plane for visualisations, with the keys and files of the
  [`fields` observer](outputs.md#3d-output-and-visualisations-the-fields-observer) and fields of its own: `delta`, the density
  contrast ρ/⟨ρ⟩_V − 1; `hTT_xx`, `hTT_xy`, `hTT_xz`, `hTT_yy`, `hTT_yz`, `hTT_zz`, the transverse-traceless part of
  γ_ij/a_V² − δ_ij, projected as the spectrum's rate is (SM Eqs. S27 and S28); `rho`, `alpha`, `chi` and `K`. The default
  is `["delta", "hTT_xy"]`. The plane passes through the box's centre unless `plane_at` is given. The wave's projection
  takes six Fourier transforms of the whole box per output, also for a plane. At second order the tensor part depends
  on the slicing, so the picture shows the waves in the run's gauge. The run
  file `verification/scalar-induced-gw/runs/sigw_n256_a1e-3_film.toml` writes 200 planes.

**Cost.** One RK4 step updates 26 values per point. On the GPU the box is padded with three ghost layers (the
periodic boundary) and needs 872 bytes per padded point: 256³ takes 15.7 GB (an RTX 4090 holds it), the papers'
512³ takes 121 GB, more than an H100's 80 GB; an H200 (141 GB) holds it. The papers' production runs take about
2300 steps at 512³.

**Several cards.** `gpus` under `[device]`, or `roemer run --gpus`, spreads the box over several cards of one computer: a number of
cards, `"all"`, or a list such as `[0, 1]`. The box is cut into blocks, and each block exchanges three layers of points with its neighbours
before every stage of a step, across the faces of the periodic box too. The results are computationally equivalent to one card's, and a
checkpoint resumes on any number of cards or on the processor. `roemer check --gpus 8 FILE` prints the blocks and the memory on each card,
also on a computer without those cards. For the papers' 512³ it gives 31.1 GB per card on four cards, 21.2 GB on six and 15.8 GB on eight.
The spectra and averages are computed on the processor, which holds the whole box as well (`roemer check` prints how much: about 195 GB
for 512³). Tested on up to four NVIDIA A100 cards in one computer: no value
differs from one card's, and a box of 384³ points ran 3.30 times as fast on four cards as on one. The FLRW exterior does not run on the GPU.

**Two computers.** `computers = ["192.168.1.2:4040"]` under `[device]`, or `roemer run --computers`, adds the cards of a second computer, where
`roemer assist` listens ([how to start it](gpu.md#several-cards-and-two-computers)). The second computer keeps its blocks on its cards; the first
has the run file, sets up the initial data, computes the spectra and averages, and writes the output and the checkpoints. The results are
computationally equivalent to one card's, and a checkpoint goes on with one computer or with two. The box is periodic, so a cut in two has two interfaces: for
512³ points about 335 MB go each way at each of a step's four stages, 1.1 s a stage over a cable that carries 0.3 GB/s. Tested in emulation
only, with two programs on one computer.

## What to check in your own run

- **Resolution of the peak.** On small grids full GR lies above the second-order calculation (22 % in peak height at
  32³ with k⋆L/2π = 2): truncation error of the fluid scheme, which is the papers' own and falls at about second order
  in Δx (`k⋆Δx` is the number to watch; at k⋆Δx = 0.26 it is about 5 %). Compare two grids before trusting a peak.
- **Small amplitudes.** The linear scalar modes leak into the TT projection on the lattice, with power relative to the
  induced waves of about (k⋆Δx)⁸/(324 A_ζ): 30 at 32³ with k⋆L/2π = 4 and A_ζ = 10⁻⁶, 4 % at 512³. Keep that ratio
  small.
- **The peak bin.** In small boxes the peak bin holds a few discrete pairs of scalar modes, so the spectrum at one
  instant also moves with the waves' phase.

## Beyond the periodic box: the FLRW exterior

A periodic box is a universe of copies: a perturbation sees its images, and the box's mean expansion responds to
its contents. For a localized perturbation (an overdensity that may collapse, say) the natural setting is a region
surrounded by the homogeneous universe. `[boundary] kind = "flrw"` gives the simplest form of that: the
outer three layers of points on every face (the reach of every stencil: the fourth-order differences, the upwind
advection, Kreiss–Oliger and WENO-Z5 with its flux difference) are set to the exact radiation background at every
Runge–Kutta stage (α = a = H₀τ, χ = a⁻², γ̃ = δ, K̂ = K_ref, Ã = Θ = Γ̃ = β = 0, Ẽ = a³ρ_ref, S̃ = 0). No interior point
then reads across the box. It is a Dirichlet condition: the solution is that of the infinite universe until the
perturbation's signals reach the layers (the coordinate light speed is 1 in conformal time; the lapse's gauge
speed √(μ_L a α) is about 2 at the start), after which they reflect, so a run must end before that. The kind
`curvature_bump` (ζ = A exp(−r²/2w²) about the box's centre, in the same long-wavelength geometry with the fluid
from the constraints) is the initial data it is meant for. It runs on the processor (the GPU refuses it).
It is experimental: its error is set by how far the true solution at the layers
is from the background, so the box must be large enough that the perturbation's influence there stays negligible
over the run; that has not yet been shown at a useful size.

A boundary that lets the perturbation leave (a radiative condition about the expanding background, as a Sommerfeld
condition is about flat space) or a matched exterior (an FLRW region joined to a refined interior) needs an outgoing
condition for the fluid and for the spacetime about a time-dependent background; that waits for a research project that needs
long runs of an isolated perturbation.

## Verification

Compared with Ning et al. 2026 (Fig. 4 of the Letter, the spectrum as a part of second-order theory): passed at A_ζ = 0.01 on
the paper's own grid of 512³ points. The peak is 0.563 where the paper has 0.54 (7.5 % allowed), the total strength 0.848 where it has
0.84 (7 % allowed), for one random field. **Strong waves need a fine grid:** with 256³ points the same run gives 24 % too low a peak and 20 % too
low a total, with 384³ the peak is within 1 %. At A_ζ = 0.004 the peak from 256³ points is 5.7 % low. `roemer check` warns of an amplitude `a_zeta` of 0.01
or more with 12.8 cells per wave of `k_star` or fewer, as with these 256³ points, and says nothing between that and the 19.2 cells of 384³. Each module also converges on cheap problems
with known answers (tests in `cosmology::convergence` and `cosmology::tests`). The FLRW exterior is measured, not
compared with a published result. The website has [the results](https://numericalsolution.com/verification/cosmology.html). The comparison's run files
are `verification/scalar-induced-gw/runs/sigw_n256_*.toml` (about an hour each on an RTX 4090).

## Not yet

Refined grids for cosmology; dust and other equations of state (the fluid, its analytic recovery, the reference
a_ref = H₀τ and the GPU kernels are those of p = ρ/3, so a ∝ t^{2/3} cannot be tested yet); branching from a
checkpoint; the papers' other gauges (cosmic-time lapse, Gamma-driver shift) and the PBH
abundance estimate. The peak structure at k/k⋆ = n/√3 and amplitudes A_ζ above 0.01 have not been
compared with a paper; strong waves need a grid of 512³ points (see above).
