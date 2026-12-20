# Plan: superradiance of scalar and Proca fields around Kerr (0.12, task C)

19 Dec 2026. Status: PLAN, nothing coded. Branch `feat/superradiance`, off `iconia/gh-shift-term` (it needs 0.11's excision).

## What is computed
A massive test field on a fixed Kerr background in Cartesian Kerr–Schild coordinates with the hole excised: a bound state with
0 < ω_R < mΩ_H grows as e^{ω_I t}, its energy as e^{2ω_I t}. Backreaction (the hole spinning down) is a later step, not part of this plan.

## Published numbers (D33), read in the papers
**Proca, the main target.** Dolan 2018 (arXiv:1806.01604), Table I, frequency domain; a = 0.99M, Mμ = 0.4, m = 1:

| S | overtone | Mω_R | Mω_I | e-folding time 1/ω_I |
|---|---|---|---|---|
| −1 | 0 | 0.35920565 | 2.36943e-4 | 4.2e3 M |
| −1 | 1 | 0.38814529 | 5.996892e-5 | 1.7e4 M |
| −1 | 2 | 0.39509028 | 1.781747e-5 | 5.6e4 M |
| 0 | 0 | 0.38959049 | 2.15992e-6 | 4.6e5 M |
| +1 | 0 | 0.39606600 | 2.565202e-10 | 3.9e9 M |

**Proca in the time domain, the same method as ours.** East 2017 (arXiv:1705.01544): Kerr–Schild coordinates, fourth order in space
and time, 7 levels of 96 × 192 points using the azimuthal symmetry, finest spacing 0.0256M or better; truncation error of ω_I at most
about 5 %; Mω_I ≈ 7e-5, 2e-4, 3e-4 at Mμ = 0.3, 0.4, 0.5 for a = 0.99. Start: χ_x = −iχ_y = A e^{−r/r₀}/√γ, the rest zero.

**Scalar.** Dolan 2013 (arXiv:1212.1477): the growth is at most Mω_I ≈ 1.72e-7 (a ≈ 0.997M), 1.5e-7 at a = 0.99M and Mμ ≈ 0.42: an
e-folding time of 6e6 M, out of reach of a 3D run. The scalar can be validated by its real frequency, or by the faster instability with
a mirror round the hole, whose rates are in the same paper (Fig. 10).

## How
1. **Field equations**: `fields::proca` as it is (Φ, a_i, E^i, the curl b^i, Z, for two real parts) and `fields::complex_scalar`, with a
   fixed background in place of the evolved metric. They use first derivatives only; Calabrese 2004 (gr-qc/0410062) finds the
   instability of a shift faster than light in second-order systems and not in fully first-order ones, so no shift term is expected
   to be needed. To be tested, not assumed.
2. **Excision** from `spacetime::gh` (copied time derivatives), boxes as in `gh::tree`.
3. **Measurement**: energy and angular momentum outside the horizon, their fluxes through it, ω_I from the slope of ln E, ω_R from E/J
   and from the phase at a point.
4. **Tests** (D30): convergence on a known solution of the Proca equations on flat space and on Kerr–Schild; the energy balance
   dE/dt = flux; processor and GPU bit for bit.
5. **Validation** (D33): the S = −1 fundamental mode of the table, three resolutions.

## Open
- **3D or reduced.** An e-folding takes 4.2e3 M and other modes must die out first, so runs of about 1e4 M or longer at h ≈ 0.025M. The cost in full
  3D is to be measured with a first prototype before choosing between 3D and the azimuthal reduction East used.
- **Tolerance**: ω_I within 5 % (East's own truncation error): approved by the Author on 19 December 2026, before any growth rate was measured. ω_R within 0.5 %: approved by the Author the same evening (the first 60M run had given 0.354 to 0.356, about 1 % low).

## Prototype, 19 December 2026

Code: `solver/src/fields/superradiance.rs` (Proca field on a stored Kerr–Schild background, on the GH grids), `gpu/src/superradiance.{rs,cu}`,
driver `gpu/examples/superradiance.rs`, `Excision::spheroid` (surface of constant Kerr radius, needed near spin M).

- Flat-space massive plane wave: orders 3.98, 4.00. SR1: GPU = processor bit for bit (on the card with the sphere; with the
  spheroid emulated only so far).
- Spin 0.7M, Mμ = 0.4, sphere of radius 1.1M, KO 0.1: blows up by 6.4M at h = 0.1M and by 4.8M at h = 0.05M (a grid-scale
  instability; its cause is **not known**). KO 0.5: stable to 200M at h = 0.1M; at h = 0.05M the energy at 16M is 0.8028, at h = 0.1M 0.8038.
  So the expectation that a fully first-order system needs no special care at the excision surface is not borne out at low dissipation.
- Where the instability sits (`solver/examples/superradiance_stability.rs`, one box, h = 0.1M): at the points next to the excision surface, in
  the diagonal directions, whatever the radius (r_ex 0.85 to 1.6M), the shape or the spin (0, 0.7M). Growth over 20M (spin 0.7M, sphere
  1.1M): KO 0.1, 0.2 and 0.3 all unstable, ever more slowly; on the tree KO 0.3 fails at 22M. Copy reach 2 instead of 3: no better.
  One-sided differences: much worse, also with KO 0.5. So it is the closure, and KO 0.5 is the working value; why the copied closure is
  unstable for this system is not derived. KO 0.5 at h = 0.05M and 0.1M (spin 0.7M): energies at 59.2M 0.2785 and 0.2793.
- The cause narrowed down (21:30). The equations as coded are strongly hyperbolic: at fixed coefficients the growth rate of short waves tends to a constant
  (at most 1.6/M at r = 1.1M, a lower-order effect; `solver/examples/proca_symbol.rs`). The instability's rate rises almost as 1/h (spin 0, r_ex 1.1M, KO 0.1:
  2.6/M at h = 0.1M, 4.8/M at 0.05M), so it is the surface's closure. **A prediction that failed**: that it comes from waves running outwards along a grid axis, and so
  would vanish for r_ex < 2M/3 (spin 0); r_ex 0.6 and 0.45M blow up faster than 1.1M. Other closures tried (not in the code), rates at KO 0.1: copying
  from the evolved point nearest to the outward normal 2.1/M, linear extrapolation along the diagonal 6.5/M and more. None is stable at KO 0.1. KO 0.5 stays.
- Spin 0.99M, spheroid of Kerr radius 0.8M, h = 0.05M, 81 points, 7 boxes, KO 0.5: stable to 60M (6 s per M). The data start with E = 0, so
  they hold the co-rotating state e^{-iωt} and the counter-rotating one, and a one-mode fit is meaningless at first. Linear
  prediction with 4 to 6 modes over t ≥ 16M or 24M: co-rotating Mω_R 0.354 to 0.356 (Dolan 2018: 0.3592; overtones still present),
  counter-rotating -0.37 to -0.38, decaying. No growth rate yet: 60M is far too short.
- The 600M run of that case (19 Dec, 20:59; stopped at 322M): Mω_R 0.3590 to 0.3600 from t ≥ 70M (Dolan 0.3592), then spoilt from about 250M by a growing
  field with negative energy and angular momentum. No growth rate.
- **Where it sits** (`SR_BLOB=1`: a Gaussian with every m; h = 0.05M, 81 points, 5 boxes): between the horizon and 1.5M, with the Gauss-constraint field Z there,
  mostly m = 0, so not superradiance. Growth of rms Z in that shell per M, 93 to 125M and 125 to 157M: r_ex 0.6M 0.024, 0.029; r_ex 0.8M 0.007, 0.011 (KO 1.0: 0.005 over the
  last 60M); r_ex 0.9M 0.0033, 0.0030, with the angular momentum's growth slowing (0.033, 0.017, 0.012 per M).
- **A mistake in the set-up found by this:** at spin 0.99M the inner horizon is at Kerr radius 0.859M. On a surface inside it the characteristics no longer all run inwards, so excision
  there (0.8M) is not well-posed. The surface must lie between 0.859 and 1.141M. (Spin 0.7M: inner horizon 0.286M, those runs are not affected.)
- At 0.9M a slower growth remains at h = 0.05M. There the layer with copied time derivatives (up to 3 points along the diagonal, 0.26M) reaches past the
  horizon at the poles, which are only 0.24M from the surface. Being tested with h = 0.025M (32 s per M, 121 points, 5 boxes, 19.5 GB of the card's 24).
- Cost, if that cures it: 32 s per M is 9 h per 1000M; an e-folding (4200M) 37 h.
- **20 Dec: the finer runs blew up** (r_ex 0.9M; h = 0.025M with finest half-width 1.5M, h = 0.03M with 1.8M: exponential from about 10 and 40M). In one box the growth
  (0.15 per M) sat on copied points at the surface, near the equator, at (0.87, 1.05, 0).
- **Likely cause:** time derivatives are copied along the grid diagonal, but on Kerr–Schild slices the light cones lean along the ingoing null direction l. A direction s is
  one-way only if 2H(l·s)² > 1. At spin 0.99M, r_ex 0.9M that fails for 69 % of the copied points (spin 0.7M: 28 %; 0: none). Not a proof: the point where the growth was largest
  passes along its diagonal, and fails along one axis.
- **Cure (`Excision::upstream`, used for every spheroid; the runs below used the same rule behind a temporary switch): copy along l, rounded to the nearest of the 26 grid directions.** It leaves 16 % of the points, within about 30° of the poles, where 2H is about 1.005 and the rounding makes 2H(l·s)² − 1 as low as −0.1 (spin 0.7M: none); whether they cause the slow growth left at h = 0.05M is not tested. One box, h = 0.03M, t = 64M: largest field 230, rising linearly
  (the box's fixed wall), against 3.9·10⁴. Five boxes, h = 0.03M: to 96M with rms Z near the horizon 1.7 to 2.0·10⁻⁴, against 0.19 and rising at 61M.
- **Start data with m = 1, h = 0.05M, to 600M (completed):** four damped or growing exponentials fitted from t₀ = 80 to 320M, ends 500 and 600M: Mω_R = 0.3590 to 0.3594
  (Dolan 0.35921), **Mω_I = 1.3 to 6.4·10⁻⁴** (Dolan 2.37·10⁻⁴): right sign and size, far from the 5 % mark. A second mode at 0.392 (about 0.3 of the amplitude) beats with the
  first every 190M and limits the fit. Near the horizon a slow growth is left at this spacing: angular momentum in r₊ to 1.5M from −0.014 (256M) to −0.12 (544M).
- That run at h = 0.03M was stopped at about 120M (near the hole rms Z 5 to 7 times below h = 0.05M, the fields agree) for **filtered start data** (`SR_FILTER`): the field averaged
  in time with e^{iΩt}, Ω = 0.3592, and Hann's window from 80 to 480M solves the same equations (linear, fixed background) and holds almost only the mode wanted.
- **h = 0.05M with filtered data, to 400M (complete; spin 0.99M, Mμ = 0.4, 81 points, 5 boxes, r_ex 0.9M, KO 0.5):**

  | | measured | Dolan 2018, Table I | difference | pass mark |
  |---|---|---|---|---|
  | Mω_I from the energy | 2.196·10⁻⁴ | 2.36943·10⁻⁴ | −7.3 % | 5 % |
  | Mω_I from the angular momentum | 2.197·10⁻⁴ | | −7.3 % | |
  | Mω_R | 0.35921 | 0.35920565 | +0.002 % | 0.5 % |

  Windows of 50M: energy 2.18 to 2.22·10⁻⁴. The second mode is 0.3 % of the first. ω_R J/E = 0.9993 (1 for m = 1). Near the horizon every quantity grows with the mode, no more.
  Predicted before the run: second mode below 1 %, ω_I within 20 %. **The 5 % mark is missed at this spacing**; h = 0.03M with the same data is running (about 12:00).
- Cost on the laptop's card: 1.7 s per M (six boxes of 65³, h = 0.1M), 10 s per M (seven of 97³, h = 0.05M).
