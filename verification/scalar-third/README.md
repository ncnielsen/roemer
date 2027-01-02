# Scalar field on a fixed spinning hole: a third calculation

An independent program for one question: what does a given set of numerical
choices do to the scalar field at the horizon of a spinning hole? It was
written from a brief and from published equations. The writer read no source of
Roemer and of no other program, and no notes on them. The expected answers were
withheld.

## Equations

The field obeys □φ + λ W(r) 𝒢 = 0 on Kerr, M = 1, spin a along z. λ = 0.001; the
equation is linear, so all tables give φ/λ.

Kerr–Schild form [1, 2]:

- g_ab = η_ab + 2H l_a l_b and g^ab = η^ab − 2H l^a l^b, H = r/Σ, Σ = r² + a²c², c = z/r;
- r² = ½(ρ + √(ρ² + 4a²z²)), ρ = x² + y² + z² − a²;
- l_a = (1, lⁱ), l^a = (−1, lⁱ), lⁱ = ((rx + ay)/(r² + a²), (ry − ax)/(r² + a²), z/r).

The determinant is −1, so Γ^a = −∂_b g^ab. As l is geodesic and lⁱ∂ᵢr = 1, this
gives Γ^a = (2/Σ) l^a. Test 1 checks it against differences of an inverted metric.

With p = ∂ₜφ:

∂ₜp = −[2 g^{ti}∂ᵢp + g^{ij}∂ᵢ∂ⱼφ − Γᵗp − Γⁱ∂ᵢφ + λW𝒢] / g^{tt}.

𝒢 = 48 (r² − a²c²)[(r² + a²c²)² − 16 r²a²c²]/Σ⁶. This equals 48 Re[(r − iac)⁻⁶],
the known result for Kerr [3]. The brief's formula is right.

## The exact average

The settled field does not depend on time or on the angle about the axis. Then
Kerr's equation reads

∂_r(Δ ∂_rφ) + ∂_c((1 − c²)∂_cφ) = −λ Σ𝒢, Δ = r² − 2r + a².

The area element of the horizon is (r₊² + a²) dc dϕ [4]. It is uniform in c. So
only the mode l = 0 enters the average:

average/λ = ∫ from r₊ to ∞ of F(r)/Δ dr, F(r) = ½ ∫∫ Σ𝒢 dc dr from r₊ to r.

W does not matter here as long as W = 1 from the horizon outwards. `exact.py`
computes the integral in two ways: by quadrature, and from modes l = 0…16 on
Chebyshev points. Without spin φ/λ = 2/r + 2/r² + 8/(3r³) [5, 6], so 11/6 at r = 2.

## Files

| File | Purpose |
|---|---|
| `field.py` | the program; `--help` lists the options |
| `exact.py` | the exact average, without a grid |
| `run_cases.sh` | runs cases A–F, then the switch runs |
| `judge.py` | compares the tables with the exact values |
| `radial.py` | the field against time without spin, from the radial equation |
| `tests.py` | the program's own tests |

    ./run_cases.sh 12 results          # all cases on 12 threads
    ./run_cases.sh 12 results '[AB]'   # cases A and B only
    python3 judge.py results

A case that is interrupted goes on from its saved state (every 10 minutes).
Finished cases are skipped. `results/status.txt` gets one line a case.

## Amendment of the brief, 2 January 2027, 02:56

Made by the judge before any case had run. The brief did not say what a mixed
difference does where it touches the cut-out. A point can have three evolved
points on every side along the axes and still touch it (644 points at h = 0.1).
The rule now:

- ∂a∂b u at a point P is the first difference along a, with P's own stencil, of
  the first differences along b. Each of these uses the stencil of its own point Q.
- A stencil depends on the evolved points on each side of its point, along its axis:
  - two or more on both sides: centred, (1, −8, 8, −1)/12h;
  - exactly one on one side: (−3, −10, 18, −6, 1)/12h at offsets −1…3, mirrored for the other side;
  - none on one side: (−25, 48, −36, 16, −3)/12h at offsets 0…4, mirrored for the other side.
- The pairs are (x,y), (x,z), (y,z), with the outer difference along the first.
- The same holds for differences of g_ab. Points with rates of their own always have centred ones.

So no cut-out point is ever read. This is `--corners own_stencils`, the default.
Two switches remain, run for A and F only: `read` (centred differences that
read the zeros in the cut-out; the default before the amendment) and `lack`
(such a point copies its rates as well).

"Evolved points on a side" is read as the unbroken row next to the point.

## Choices that the brief leaves open

1. **Mixed differences beside the cut-out:** closed by the amendment above.
2. **Values inside the cut-out** stay at their start value, zero.
3. **The cut-out in the larger boxes** follows the same rule in every box.
4. **What is copied:** the whole rates, with dissipation and shift term.
5. **Direction B, ties:** the first of the directions in the order −1, 0, 1 for x, y, z.
6. **Time interpolation:** the parabola through the old value, the old rate and
   the new value of the larger box. It needs no earlier level. The stages of
   the smaller box take the parabola's value at the time of the stage.
7. **Values back to the larger box:** points at least 6 small spacings from the
   smaller box's edge.
8. **Outer edge:** fourth-order slopes, one-sided in the two outermost points.
   The condition acts on φ and p.
9. **Average:** 24 Gauss points in c and 48 angles; six-point Lagrange
   interpolation an axis in the finest box. The program stops if a cut-out point
   would enter.
10. **Points half a spacing aside:** all boxes move together by half the finest
    spacing along x, y and z. So points of two boxes still coincide.
11. **Table to 100 M:** 100 is no multiple of 1.6. Runs go to 100.8 M, and the
    judge draws a straight line between 99.2 and 100.8 M.
12. **Differences for Γ^a** use the spacing of each box and the metric's own
    values. At points with rates of their own it never enters the cut-out.
13. **W = 1 throughout:** A and F differ only in the zone. So it is one run, `AF_no_window`.
14. **Without a cut-out:** see below.

## Without a cut-out

No signal leaves the region between the horizons of Kerr. So any smooth
change of the equation inside a surface there cannot reach the outside.
`--inside fill` uses this. 2H and the source are multiplied by a step
s⁴(35 − 84s + 70s² − 20s³), s = r/r_b, which reaches 1 at r_b = √(r_c² − a²). This
spheroid lies inside the sphere r_c. So the equation is exact for all points
outside r_c, and every point uses the same centred differences. Inside, φ and p
are damped with the rate 1 − step. Γ^a = l^a(2 step/Σ + 2H step′) there. On the
grid, errors of the inside can still leak out by a few points; they fall with h.

## Tests: criteria, set before the tests were run

1. **Remainder of □φ.** Plane waves for φ and p, a = 0.6, points with
   x² + y² + z² ≥ 1.05², spacings 0.1, 0.05, 0.025, dissipation and shift term on.
   The exact value comes from a metric inverted numerically. Criterion: the rms
   remainder of ∂ₜp falls with order 3.7 to 4.3 between the last two spacings,
   for exact Γ^a and for differences.
2. **Wave packet through the boxes' edges.** Flat space, three boxes, a spherical
   packet about a point off the centre, N = 33, 49, 65, 81, to t = 6. Criterion:
   the rms error of φ and that of p each fall with order 3 or better in both of
   the two finest pairs.
3. **No spin, everything smooth.** a = 0, no cut-out, exact Γ^a, h = 0.1, N = 57,
   to 60.8 M (short for a slow machine). Criterion: the average is within 0.3 %
   of 11/6. The full length with N = 65 is the run `T3_full`, same criterion at 100 M.
4. **Exact average.** Criterion: quadrature, modes, and both with fewer points
   agree within 10⁻¹⁰ for a = 0, 0.5, 0.6; without spin 11/6 within 10⁻¹².
5. **Any thread count.** Criterion: one and many threads give the same table,
   byte by byte. It needs a machine with free cores.
6. **Resuming.** Criterion: a stopped and resumed run gives the same table as an
   unbroken one, byte by byte.
7. **All cases can be set up.** `CHECK=1 ./run_cases.sh 1 FOLDER`. Criterion:
   in every case each point finds a source to copy from, and no cut-out point
   enters the interpolation at the horizon.

8. **Mixed differences beside the cut-out** (added with the amendment, before it
   was run). (a) Plane waves as in test 1, a = 0.6, r_c = 1.05, spacings 0.1, 0.05,
   0.025, with NaN in the cut-out, for exact Γ^a and for differences. The set is
   every point with rates of its own whose centred mixed differences would touch
   the cut-out. The set changes with the spacing, so the order is taken from the
   first to the last spacing. Criterion: the rms and the largest remainder of
   ∂ₜp both fall with order 3.0 or better. (b) Case A, also with direction B and with points half a
   spacing aside, to 1.6 M. Criterion: with NaN instead of zeros in the cut-out
   every evolved point and the average are the same, bit by bit.

Tests 1, 6 and 7 are run again with the amended program.

## Results of the tests

Run on a laptop with one thread, 2 January 2027. Tests 1, 6, 7 and 8 are of the
amended program. Tests 2 and 3 have no cut-out, so the amendment does not touch them.

| Test | Result |
|---|---|
| 1, exact Γ^a | **passed**: rms remainder 5.1·10⁻⁶, 3.2·10⁻⁷, 2.0·10⁻⁸; orders 4.00 and 4.00 |
| 1, Γ^a from differences | **passed**: 2.1·10⁻⁴, 1.3·10⁻⁵, 8.2·10⁻⁷; orders 4.00 and 4.00 |
| 2 | **passed**: orders of φ 5.05, 4.84, 4.63; of p 4.99, 4.92, 4.68 |
| 3 | **passed**, not by much: average 1.8380414 at 60.8 M, +0.257 % |
| 4 | **passed**: largest spread 2·10⁻¹³; without spin 11/6 within 10⁻¹⁴ |
| 5 | **not run yet**: it needs free cores. `python3 tests.py 12 5` |
| 6 | **passed** |
| 7 | **passed** for all 24 runs |
| 8a, exact Γ^a | **passed**: whole order 3.81 (rms) and 3.47 (largest) |
| 8a, Γ^a from differences | **failed**: 3.08 (rms) passes, 2.88 (largest) misses 3.0 |
| 8b | **passed** in all three set-ups |

**The miss in 8a.** The remainders were 1.3·10⁻⁴, 1.9·10⁻⁵, 1.9·10⁻⁶ (rms) and
6.8·10⁻⁴, 1.1·10⁻⁴, 1.2·10⁻⁵ (largest). A look afterwards at the error of Γ^a alone,
which has no mixed difference in it, gave the same numbers within about 1 %. At
the 644 points of the first spacing, kept fixed, that error falls with orders
3.93 and 3.98 (largest). But with a smaller spacing the set moves inwards, from
a distance of 1.21 to 1.10, where the metric is steeper. So the miss comes from
the test's moving points and the differenced Γ^a, not from the mixed
differences. The criterion and the miss stand.

| Spin | Exact average/λ |
|---|---|
| 0 | 1.83333333333 (11/6) |
| 0.5 | 1.76653518614 |
| 0.6 | 1.71623974617 |

The two calculations agree to 12 digits after the point.

**Cost.** Case A takes 14.5 s per M on one laptop thread beside other work, so about
25 minutes. Case B has 3.7 times the points and 1.5 times the steps.

### The field is still settling at 100 M

Test 3 showed that the average first rises above the exact value, by 6 % near
25 M. `radial.py` was written after that, to see whether this is real. It solves
the radial equation without spin, on a line, with its own differences. It gives
the same rise. Against 11/6 it has −0.01 % at 60.8 M, +0.10 % at 80 M and +0.05 % at
100 M; its own error is below 0.01 %. Two things follow:

- At 60.8 M the three-dimensional run lies 0.27 % above the radial one. So nearly
  all of the difference in test 3 is error of the grid at h = 0.1.
- A perfect run without spin would show about +0.05 % at 100 M, and a change of
  about −0.04 % from 80 to 100 M. With spin something similar is likely. A
  difference from the exact value of that size says nothing about the method.

## Sources

1. R. P. Kerr, Phys. Rev. Lett. 11, 237 (1963).
2. M. Visser, "The Kerr spacetime: a brief introduction", arXiv:0706.0622.
3. C. Cherubini et al., Int. J. Mod. Phys. D 11, 827 (2002), arXiv:gr-qc/0302095.
4. E. Poisson, A Relativist's Toolkit, Cambridge University Press (2004), chapter 5.
5. N. Yunes and L. C. Stein, Phys. Rev. D 83, 104002 (2011), arXiv:1101.2921.
6. T. P. Sotiriou and S.-Y. Zhou, Phys. Rev. D 90, 124063 (2014), arXiv:1408.1698.
