# Which diffusion time comes nearer to transport? Plan and criteria (29 December 2026)

Written and committed before any luminosity of this study is computed. The decision behind it is D149: both versions of the leakage's
diffusion time are tested on more stars for 0.18. Roemer's default is not changed here, whatever comes out.

## The question

The leakage damps each free rate, R_eff = R/(1 + t_diff/t_loss). Three versions of t_diff:

| Name | t_diff | Where it comes from |
|---|---|---|
| **K6** | 6 τ²/(c κ) | Roemer today: τ/κ, with the cell's own κ, stands for the length of the way out |
| **L3** | 3 (Δs/c) τ | Ruffert, Janka & Schäfer 1996, A21: Δs = s₂ − s₁ is the real length of the path along which τ is taken |
| **L6** | 6 (Δs/c) τ | the same with the doubled time of O'Connor & Ott 2010 |

Everything else is the same in the three: star, rates, opacities, degeneracies, optical depths.

**What the paper leaves open:** where the path ends. Here it ends at the star's surface (density 6.2 × 10⁷ g/cm³), as in the table of the earlier
study. A second end, the radius where the density is 10¹⁰ g/cm³, is reported without a criterion.

**Known before this plan.** For star 1 the leakage's luminosities with K6, the lengths τ/κ and Δs at five radii, and three luminosities of a full transport
calculation were published in [`../neutrino-leakage-convergence/`](../neutrino-leakage-convergence/). So star 1 is computed and shown but does not count. Of the other eight only masses,
radii and temperatures are known (`stars.py` was run for them). No luminosity with L3 or L6 is known for any star.

## The stars

Spherical, at rest, TOV; Y_e of the table's cold β-equilibrium. "Cold structure": pressure of 0.01 MeV, then heated where ρ > 10¹⁰ g/cm³, as the star of the
earlier studies; colder matter outside neither absorbs nor emits. "Hot envelope": the pressure is that of the hot matter, so the star swells and has no edge in temperature.

| Star | Table | Central density, g/cm³ | M | Temperature, MeV |
|---|---|---|---|---|
| 1 (known, does not count) | LS220 | 8 × 10¹⁴ | 1.50 | 10 |
| 2 | LS220 | 8 × 10¹⁴ | 1.50 | 5 |
| 3 | LS220 | 8 × 10¹⁴ | 1.50 | 20 |
| 4 hot middle | LS220 | 8 × 10¹⁴ | 1.50 | 2 + 28 (ρ/ρ_c)^(1/3) |
| 5 hot shell | LS220 | 8 × 10¹⁴ | 1.50 | 5 + 20 exp(−2 (log₁₀ρ − 14)²) |
| 6 light | LS220 | 4 × 10¹⁴ | 0.65 | 10 |
| 7 hot envelope | LS220 | 8 × 10¹⁴ | 1.60 | 20, below 10¹⁴ g/cm³ 20 (ρ/10¹⁴)^0.3 |
| 8 | APR | 8 × 10¹⁴ | 1.52 | 10 |
| 9 hot envelope | APR | 1 × 10¹⁵ | 1.92 | as 7 |

## The leakage

Along the radius, in the limit of zero spacing: κ(τ) solved at each node, the trapezoidal rule on nodes between which density and temperature change
by less than a fixed small factor. Luminosity and number rate at infinity: L = ∫ α²√γ Q_eff d³x and N = ∫ α√γ R_eff d³x; ν_x is all four species.

## The reference: stationary transport in the same star

On each ray of the static metric, with isotropic elastic scattering,
dI/dℓ = j − (κ_a + κ_s) I + κ_s J + the redshift, solved with α⁴I for the energy and α³I for the number, which are constant along a ray in vacuum. Rays tangent to every shell and through the
centre, linear source function between nodes; the two moment equations with the rays' Eddington factor make the iteration converge at any depth. L is the flux at infinity.
Three references, because the leakage's data do not fix the transport uniquely:

- **T1, grey, the leakage's emission.** j is the leakage's free rate, κ_t the leakage's opacity, and κ_a = (free rate)/(c × equilibrium density), so that opaque matter holds
  the equilibrium density which the leakage assumes; κ_s = κ_t − κ_a. Where κ_a > κ_t, κ_t = κ_a. In transparent matter T1 and the leakage are the same by construction. **T1 is the main reference.**
- **T2, grey, the leakage's absorption,** as Roemer's M1 takes it: for ν_e and ν̄_e the leakage's κ_a and κ_s, and j = κ_a × c × equilibrium density; for ν_x j is the free rate, κ_a as in T1, added to κ_s.
- **S, with the energy resolved.** κ_s ∝ ε², absorption on nucleons ∝ ε² with the electrons' blocking at ε, the pair processes' absorption independent of ε; each energy at infinity is a problem by itself.
  The leakage's averages of these opacities over the equilibrium spectrum are those of the grey references.

**What they decide:** what stationary neutrinos do in this frozen star with these opacities, so how well a formula for t_diff stands for diffusion. **What they do not decide:** whether the opacities are right;
what happens when the matter cools or changes its Y_e, or moves; stars that are not spheres; heating (the leakage has none, the references count the net loss). T1 and T2 do not
know that low energies escape from deeper; S does, but without energy exchange in scattering, and with rough spectra of the pair processes.

## Checks of the reference and of the program

1. Uniform sphere in flat space that absorbs and emits, depths 0.1, 1 and 10 along the radius: L within 0.5 % of the closed formula.
2. A thick sphere that only scatters, with a source in its middle: at the surface J/H within 0.5 % of √3, and deep below it Hopf's constant within 0.5 % of 0.7104.
3. Star 1's metric with made-up smooth opacities (scattering depth about 5, absorption about 0.5), against a Monte Carlo program that shares no solver with this one: L within three standard deviations, one of
   which is at most 0.3 %.
4. For every star and reference, half the steps in radius (and with S also twice the energies): L and N of each species change by less than 1 %.
5. For the same, L from the moment equations and from the rays at the surface agree to 0.5 %.
6. Star 1 with K6: L within 0.5 % of the earlier study's reference R. Star 8 with K6: within 0.5 % of Roemer's own integration along the radius (its test, given the second table). For every star and version, half the steps: L and N change by less than 0.5 %.

A star or reference that misses 4 or 5 is shown and does not count.

## What is compared, and the rule for "nearer to transport"

Shown for each star, version and reference: L of ν_e, ν̄_e and ν_x, the mean energy L/N of each, the total cooling (sum of the three L), each over the transport's.

**Distance** of a version from a reference on a star: E = the root of the mean of the three ln²(L_leakage/L_transport). E = 0.10 is about 10 %.

**On one star** one version is nearer than another if its E is smaller by at least 0.10. Otherwise the star is undecided.

**Over the stars,** for one reference: version X is nearer than Y if X is nearer on at least 6 of the 8 stars that count, Y is nearer on at most one, and the median of E over the 8 is smaller for X by at least 0.10.
(If stars drop out by checks 4 or 5: at least three quarters of those left, and at least five left.)

**The verdict** on a pair (K6 with L3, K6 with L6): "X is nearer to transport" if this holds with T1 and with T2. Otherwise **undecided**. If S gives the same as T1 and T2 the verdict is called confirmed; if S says
undecided it stays, "not confirmed with the energy resolved"; if S says the opposite, the verdict is undecided. L3 against L6 is reported by the same rule.

**Reported without a criterion:**
- the distance in the mean energies, by the same root of the mean square, and the total cooling;
- for each star the factor D that makes E smallest, for τ²/κ and for Δs τ, and how much it scatters over the stars: a formula whose best factor is the same on all stars has the right form;
- Δs ended at 10¹⁰ g/cm³;
- depths and lengths along the nearest axis, the limit of the sweeps on a cubic grid (with κ taken from the integration along the radius);
- cells of 0.3, 0.15, 0.075 along the radius (16 positions of the surface in its cell), to see whether the order of the versions is the same at spacings that are run.

## Predictions

1. On the stars with a cold structure (1 to 6, 8) τ/κ is much shorter than Δs in the layer that shines, so K6 gives the most light, L3 less, L6 the least, for every species.
2. On star 1 K6 is too bright in ν_e and ν̄_e against T1; L3 comes nearer there. For ν_x K6 is already too faint, and L3 and L6 make it worse.
3. L6 is too faint on most stars.
4. On the hot envelopes (7, 9) the opacity falls over a length that is comparable to Δs, so K6 and L3 differ least there, by less than 30 % in L.
5. Over the stars: L3 nearer than K6 for ν_e and ν̄_e on most, but the rule ends "undecided", because of ν_x and the hot envelopes.
6. S is brighter than T1 in ν_x, because low energies escape from deeper, and its mean energies are lower than the leakage's.

A criterion that is missed stays on record as missed. A puzzling number is reported, without a suspect.

## Added later the same day, without a criterion

Nothing above is changed. When this was written the luminosities of star 1, and of T1 and T2 on star 7, had been seen, and no others.

On star 7's envelope the leakage's free emission of ν_e is up to 1000 times what its own κ_a would emit at the equilibrium density that the leakage uses where τ is small (degeneracy zero):
the envelope has the Y_e of cold matter and is hot, so it is far from β-equilibrium. T1 answers this with a κ_a up to 1000 times the leakage's, T2 with an emission up to 1000 times weaker.
So a further reference is shown: **T3, grey, the leakage's free rate as j and the leakage's own κ_a and κ_s,** nothing replaced (for ν_x the same as T2). It does not hold the equilibrium density in opaque matter
unless the leakage's rates balance there. It takes no part in the verdicts; what the rule would say with it is shown.
