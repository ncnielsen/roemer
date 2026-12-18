# Neutrinos: leakage

*New in 0.10 (in development).*

Hot, dense matter after a merger cools by emitting neutrinos, and the electron neutrinos and antineutrinos change
its electron fraction Y_e as they go. Both matter for what a merger ejects: how much, how fast, and which elements
it makes. The software has a **leakage scheme**: the energy and the lepton number that neutrinos carry away, as
sources in the fluid's equations. The neutrinos themselves are not evolved (that is the M1 transport, which comes
later in 0.10 and will take its emission rates and opacities from this layer).

Leakage needs a tabulated equation of state ([Tabulated nuclear equations of state](fluids.md#tabulated-nuclear-equations-of-state)):
the rates depend on the chemical potentials μ_e, μ_p, μ_n and the free nucleons' mass fractions X_n, X_p, which
the software reads from the same stellarcollapse.org table (the `mu_e`, `mu_p`, `mu_n`, `Xn`, `Xp` datasets) and
interpolates as it interpolates the pressure.

```toml
[neutrinos]
scheme = "leakage"

[[observe]]
kind = "neutrinos"
every = 1.0
```

The other keys and the observer's columns are in the [run-file reference](run-files.md#format-2).

## Which scheme, and why

The 0.10 frontier study (Wen et al. 2026, arXiv:2605.30548) evolves neutrinos with THC_M1 next to IllinoisGRMHD.
THC's weak rates cite Galeazzi et al. 2013 (Phys. Rev. D 88, 064009) and Radice et al. 2016 (MNRAS 460, 3255);
both follow "very closely" the leakage of Ruffert, Janka & Schäfer 1996 (A&A 311, 532, appendices A and B).
IllinoisGRMHD's own leakage, NRPyLeakage in GRHayL (Werneck et al. 2023, Phys. Rev. D 107, 044037, sec. II.B),
implements the same rates, adds nucleon–nucleon bremsstrahlung (Burrows, Reddy & Thompson 2006) and computes
optical depths by the local "path of least resistance" of Neilsen et al. 2014 (Phys. Rev. D 89, 104029), which
Radice et al. 2016 also name for THC. That is the scheme here, equation for equation:

- **Species**: ν_e, ν̄_e, and ν_x standing for each of ν_μ, ν̄_μ, ν_τ, ν̄_τ (the matter loses four times ν_x's
  energy).
- **Emission**: β-processes (electron capture on protons, positron capture on neutrons), e⁺e⁻ pair annihilation,
  transverse plasmon decay (Ruffert et al. B1–B17), and bremsstrahlung, each with its Pauli blocking factors.
  The neutrinos' degeneracy goes from β-equilibrium in opaque matter to zero in transparent matter as
  1 − e^{−τ} (Ruffert et al. A3–A5).
- **Opacities**: scattering on free nucleons and absorption of ν_e on neutrons and ν̄_e on protons, averaged over
  the neutrino spectrum for the number (κ₀) and the energy (κ₁) (A6–A19).
- **Effective rates**: each free rate is damped by the time neutrinos need to diffuse out,
  R_eff = R/(1 + t_diff/t_loss), t_diff = D τ²/(c κ) with D = 6 (NRPyLeakage's choice; Ruffert et al. wrote 3 and
  "to be calibrated": `diffusion_factor`).
- **Optical depths**: each cell takes the least, over its six face neighbours, of the neighbour's depth plus the
  proper distance times the mean opacity of the two cells. The sweeps are repeated over all levels at the start
  until the depths stop changing; during the run each box sweeps once per step (Neilsen et al.: "no explicit
  iteration" was needed), its ghost cells taking the parent's depths and the parent the mean of its children.
  Only face neighbours: off the axes a path of least resistance on a cubic grid is a city-block path, so depths
  there can come out up to √3 too large (the test below measures it).

The equations with their numbers, the constants and the choices where the paper leaves one are written out at the
top of the source, `solver/src/neutrinos.rs`.

## How it couples to the fluid and the spacetime

The leakage is applied **operator split**, as in THC (Radice et al. 2016, appendix B): each box, at the start of
each of its steps (a refined box twice per parent step), sweeps its optical depths and changes τ, S_i and D Y_e of
its cells above the atmosphere by the sources over its step. In the densitized Valencia variables:

∂_t(√γ τ) = α√γ W Q,   ∂_t(√γ S_j) = α√γ W v_j Q,   ∂_t(√γ D Y_e) = α√γ R,

with Q the energy and R the lepton number (as rest mass) the matter gains per volume and time in its own frame
(negative: neutrinos leave). The energy and Y_e are advanced semi-implicitly where they fall (u ← u/(1 − f Δt/u),
which keeps them positive), the momentum explicitly. Refluxing is untouched (sources are not fluxes). The neutrinos
that leak are not part of the stress-energy: they stream away freely (Galeazzi et al. sec. II.B), so the spacetime
sees what the fluid keeps, at every Runge–Kutta stage.

## What it gives you

The `neutrinos` observer writes, per species, the energy L (erg/s) and the number N (1/s) the matter emits per
coordinate time, summed over the composite grid, and the mean energy L/N (MeV); ν_x for the four heavy species
together. L is the energy lost as Eulerian observers measure it, so ∫ L dt is exactly what τ loses (the budget
test below checks it); the redshift to infinity is not applied.

## What the software checks for you

| Test | Result |
|---|---|
| Fermi integrals F₂ … F₅ (Takahashi et al. 1978, as NRPyLeakage) against quadrature, z from −30 to 60 | within 2.3 × 10⁻³, 1.3 × 10⁻³, 9.6 × 10⁻⁴, 5.2 × 10⁻⁴ |
| Opacities, free and effective rates against Ruffert et al.'s appendices written out independently, 450 states (10⁸ … 8 × 10¹⁴ g/cm³, 0.3 … 40 MeV, Y_e 0.03 … 0.55, transparent to opaque) | equal to 4 × 10⁻¹⁴ |
| Optical depth of a uniform sphere (κ constant, depth 195 at its centre) against κ(R − r) | next to the axes within 0.28 κh (one level) and 0.21 κh_coarse (two levels, a box across the surface), the surface lying between cell centres; elsewhere at most 1.44 times the straight-ray depth (city-block paths; bound √3) |
| An optically thin gas (NRPyLeakage's test: T = 1 MeV, Y_e 0.5 and 0.005) against the one-zone equations integrated by RK4 | errors in the change of Y_e and ε of 1.2 × 10⁻² and 3.3 × 10⁻³ (Y_e 0.5) and 1.1 × 10⁻³, 2.6 × 10⁻³ (Y_e 0.005) with 100 steps, falling at first order (2.5 × 10⁻², 6.7 × 10⁻³ with 50) |
| Zero rates (every process off): a hot sphere on two levels | bit for bit the run without neutrinos (326 144 values) |
| The budget: energy and lepton number a hot sphere on two levels loses against ∫ L dt and m_u ∫ (N_ν̄e − N_νe) dt | within 3.3 % and 2.6 % (8 coarse steps: 5.7 %, 4.9 %; first order in the step) |
| LS220 (`NR_EOS_TABLE=… cargo test … leakage_with_a_real_table -- --ignored`): the 1.5 M_☉ star of the cold slice heated to 10 MeV | opaque (τ_νe ≈ 2600 at the centre); L = 1.63 × 10⁵², 1.73 × 10⁵², 4.9 × 10⁵¹ erg/s (ν_e, ν̄_e, ν_x) on two levels, within 9 % of one level; mean energies 22–35 MeV (≈ 3T) |
| A run file with `[neutrinos]` on two levels | the keys checked; stopped with a checkpoint and resumed (the optical depths in it), equal to the run straight through bit for bit |
| GPU (emulated; on the card still to run) | the device functions give the processor's values bit for bit, also compiled as C++ (GF22, 4500 values); a hot leaking star on one level (GF23) and on two levels (GR26), coupled and Cowling, every value equal after every step, the optical depths included; zero rates on the GPU equal the run without neutrinos |

## Not yet

Neutrino absorption and heating (leakage only removes), the redshift of the luminosities to infinity, muons, and
the M1 transport: next in 0.10. The heavy nuclei's coherent scattering (Galeazzi et al.'s addition) is not
included, as in NRPyLeakage.
