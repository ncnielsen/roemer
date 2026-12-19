# The generalized harmonic formulation and excision

*Release 0.11 (in development on its branch).* Next to Z4c, CCZ4, Z4cc and BSSN, Roemer evolves the Einstein
equations in the generalized harmonic (GH) formulation, with black holes excised instead of punctured. It is the
form the scalar–Gauss–Bonnet theory of 0.11 builds on (modified harmonic gauge).

## The equations

The second-order GH system with constraint damping (Lindblom et al. 2006, CQG 23, S447, gr-qc/0512093, Eq. 18; the
system of Gundlach et al. 2005 and Pretorius 2005):

```text
g^cd ∂_c∂_d g_ab = −2∇_(a H_b) + 2 g^cd g^ef (∂_e g_ca ∂_f g_db − Γ_ace Γ_bdf) + γ₀ [2δ^c_(a t_b) − g_ab t^c] C_c
C_a = H_a + Γ_a,   Γ_a = g^bc Γ_abc
```

evolving g_ab and Q_ab = ∂_t g_ab (24 fields per point with the stored gauge source H_a) with fourth-order finite
differences, RK4 and Kreiss–Oliger dissipation, as East & Ripley 2021 (PRD 103, 044040, arXiv:2011.03547) evolve
{g_ab, ∂_0 g_ab}. Their modified harmonic equations reduce to this system when the two auxiliary metrics equal the
spacetime metric (their Appendix C, κ = −γ₀).

**Why the second-order form and not the first-order one** (ψ_ab, Π_ab, Φ_iab of Lindblom et al.): scalar–Gauss–Bonnet
gravity in modified harmonic gauge (Kovács & Reall 2020, arXiv:2003.08398) is evolved in exactly this form by East &
Ripley: their equations are A^cd_ab ∂_0² g_cd + … = F_ab (their Eq. 11), solved for ∂_0² g at each point, and contain
second derivatives of the metric in the Gauss–Bonnet terms. Extending this code to sGB replaces the division by g^tt
with that linear solve and adds F_ab; the fields, stencils, excision and refinement stay. A first-order version
"would require introducing a new evolution variable constrained to be equal to ∂_α g_ab" (East & Ripley, Sec. IV A).

The **gauge source** is H_a = stored H_a + F_a(g): the stored part is the data's own (−Γ_a of the initial slice, so
that Kerr–Schild coordinates stay Kerr–Schild), frozen or advected with the black hole's velocity, or zero (harmonic
coordinates); F_a is the damped-wave gauge of Lindblom & Szilágyi 2009 (PRD 80, 084019, Eq. A15),
F_a = μ_L log(γ^p/N) t_a − μ_S N⁻¹ g_ai N^i, off unless μ_L or μ_S is set.

## Excision

The points inside a sphere within the apparent horizon are not evolved. The evolved points next to it use fourth-order
biased or one-sided differences that do not reach into the sphere (per axis, chosen from how many evolved points lie on
each side), and dissipation only along axes with three evolved points on both sides. Inside the horizon every
characteristic leaves the evolved region through the excision surface, so no boundary condition is needed there. The
excised shell next to the surface (4√3 h deep) is refilled after every step by cubic extrapolation along the grid line
pointing away from the centre: nothing evolved reads it, the measurements see smooth values, and a point the sphere
moves off starts from them. On refined grids the same sphere is excised on every box; the boxes follow the black hole
by whole parent cells, and with `from_horizon = true` the sphere follows the horizon the `horizon` observer finds
(radius = `buffer` × its mean radius).

## Run files

```toml
format = 3
[grid]
spacing = 0.4
points = 41
levels = 3
boundary = "radiative"   # or "fixed": level 0's band keeps its values (stationary data)
follow = true
[initial_data]
kind = "kerr_schild"     # also "flat", "gauge_wave", "linear_wave" (amplitude)
mass = 1.0
spin = 0.0
velocity = [0.1, 0.0, 0.0]
[evolution]
formulation = "gh"
t_end = 50.0
courant = 0.25
dissipation = 0.1
[evolution.gh]
gamma0 = 1.0             # constraint damping, about 1/M
gauge_source = "initial" # or "harmonic"
mu_l = 0.0               # damped-wave gauge
mu_s = 0.0
[excision]
radius = 1.5
from_horizon = true
buffer = 0.75
[device]
kind = "cpu"             # or "gpu"
[[observe]]
kind = "constraints"     # RMS of |C_a|, Hamiltonian and momentum constraints outside the horizon
every = 1.0
[[observe]]
kind = "horizon"
every = 2.0
```

`roemer run` and `roemer check` read these files (`formulation = "gh"` sends them to the GH reader); runs write
`<name>.h5` and resume from `checkpoints/<name>.ckpt`. The Hamiltonian and momentum constraints and the horizon are
measured by the Z4c code's own measurements on the same spacetime (the GH state converted to ADM data).

## GPU

`[device] kind = "gpu"` runs every step on the card (kernels `gh.cu`): right-hand side with the excision stencils,
the radiative band, RK4, the refill, the band of refined boxes and their restriction. The results equal the
processor's bit for bit (tests GH1–GH3, checked without a card with `--features emulate`). A box move or a new
excision mask is made on the processor and uploaded.

## What the tests show

GHCONV_TABLE

## Not yet

Merging boxes (binary black holes need it), constraint-preserving outer boundaries (roadmap 7c), adaptive
refinement, initial data other than the built-in kinds, Ψ₄ extraction from GH runs, and the coalesced (structure of
arrays) layout on the GPU.
