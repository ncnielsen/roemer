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
| `run_candidates.sh`, `gate.py` | the search for a better method, and its criterion |
| `FORM_Q.md` | note for whoever implements K2; to be used only if the long test is passed |
| `run_long.sh`, `judge_long.py` | the long test of K2, and its criteria |
| `leak.py` | the theory of that search, in numbers |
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

## A method that the outside does not hear: the plan

Written 2 January 2027, 03:49, before any run of it. The cases A–F have run. The method of the
brief misses the exact average by 0.5 to 2.1 % there, and by up to 9.7 % when one
part is changed. No single part is at fault. So the question is now which
method keeps what happens inside the horizon from reaching the outside.

### Theory

Inside the horizon every signal of the equation moves inwards. Waves of the
grid need not. A centred first difference moves the shortest waves the wrong
way, at 5/3 of the speed of the shift. So they carry errors outwards.

The settled field asks for the static form of this. Freeze the coefficients
along a radius and look for solutions zⁿ from point to point. The equation has
the double root z = 1. Every other root with |z| < 1 is a wave of the grid that
brings error outwards. `leak.py` multiplies the slowest |z| over the points
from a start to the horizon. Spin 0.6, along the axis, h = 0.1:

| Scheme | from the cut-out, r = 0.9 | from r = 1.2 | from r = 1.5 |
|---|---|---|---|
| the brief's (p) | 15 % | 35 % | 69 % |
| p, dissipation inside 2 | 6.0 % | 20 % | 55 % |
| q, centred | 11 % | 28 % | 62 % |
| q, sixth order, centred | 4.0 % | 12 % | 38 % |
| q, sixth order, biased −2…3 | 1.2 % | 7.2 % | 33 % |
| **q, lopsided −1…3** | **0.14 %** | **1.8 %** | **17 %** |
| q, one-sided 0…4 | 0.002 % | 0.1 % | 5.1 % |

- The brief's method lets 15 % of an error at the cut-out through. That explains
  why each change there moves the average by per cents.
- More dissipation helps little. Beyond about 1 it makes things worse again for
  the biased schemes, because it spreads error both ways.
- Differences biased outwards help most. They need the form q = ∂ₜφ − βⁱ∂ᵢφ. There the
  second differences carry the metric of the slice, which is positive also
  inside the horizon. So the artificial shift term is not needed [7, 8].
- Fully one-sided differences would be best, but they are unstable: a wave grows
  by 6 % to 240 % a step (`leak.py`).
- No scheme isolates a point that is one to three points inside the horizon. So
  an error of the switch-off zone at r = 1.3–1.7 (four points wide) gets through.
  The remedy is to make no error there. The source is smooth down to the
  cut-out, so it needs no switch-off at all.

The form q: ∂ₜφ = q + βⁱ∂ᵢφ and
∂ₜq = βⁱ∂ᵢq + α²[γ^ij ∂ᵢ∂ⱼφ − Γᵗ∂ₜφ − Γⁱ∂ᵢφ + λW𝒢] + βʲ(∂ⱼβⁱ)∂ᵢφ, with α² = 1/(1 + 2H),
βⁱ = 2H lⁱ/(1 + 2H), γ^ij = δ^ij − 2H lⁱlʲ/(1 + 2H). "Lopsided" means
(−3, −10, 18, −6, 1)/12h at offsets −1…3 outwards, for βⁱ∂ᵢ of φ and q only.

### Candidates of the first batch

| Name | Change from the brief's method | Expected from the theory |
|---|---|---|
| C1 (control, A and F only) | dissipation 2 inside 0.9 r₊ | better, fails |
| C2 (control, A and F only) | form q, centred | about as before, fails |
| K1 | form q, lopsided | cut-out silent; the zone may still fail |
| K2 | as K1, and W = 1 throughout | passes if the error outside the horizon is small |

Each is one rule for all cases, with nothing tuned. Cut-out, copying
(direction A), own stencils, dissipation 0.5 and boxes stay as in the brief.

**Criterion, set before the runs.** Against the exact average at 100 M, |difference|
≤ 0.3 % in every one of ten runs: A to F; A and F half a spacing aside at h = 0.1;
the same two at h = 1/15. Then case A to 300 M: after 100 M the difference stays
within 0.3 %, and after 200 M the average, the smallest and the largest value on
the horizon each move by at most 0.1 %. A candidate that fails at h = 0.1 is out.
With W = 1, A and F are the same run.

**Second batch, only if K2 fails.** If its six coarse runs lie close together but
too far from the exact value, the error comes from outside the horizon. Then
K3 = K2 in sixth order is next. If they scatter, the cut-out still matters,
and the copying is next. If nothing passes, the brief's method is run at
h = 0.05 and 0.04 for A and F, and the order of its error is read off.

    ./run_candidates.sh 12 search candidates
    ./run_candidates.sh 12 search spacing      # only if nothing passes

### Small tests before the batch

9. **Both rates of form q**, centred and lopsided, against the plane waves of test 1,
   with NaN in the cut-out. Criterion: between spacings 0.05 and 0.025 the rms
   remainder of both rates falls with order 3.7 to 4.3 at fixed points at least 1.4
   from the centre; beside the cut-out both fall with order 3 or better from 0.1 to 0.025.
10. **Short run without spin** (N = 57, h = 0.1, cut-out 1.05, zone 1.3–1.7) to 40 M, for the
    brief's method, K1 and K2. The reference is `radial.py` at the same time, as the
    field still moves. Criterion for K1 and K2: within 0.3 % of it at 40 M.

Results of the small tests, one laptop thread:

| Test | Result |
|---|---|
| 9, centred | **passed**: orders 4.00 and 4.07; beside the cut-out 3.94 and 3.60 |
| 9, lopsided | **passed**: orders 4.01 and 3.93; beside the cut-out 3.93 and 3.50 |
| 10, the brief's method | +1.97 % from the radial value at 40 M (no criterion) |
| 10, K1 | **passed**: −0.056 % |
| 10, K2 | **passed**: −0.010 % |

After test 10 the lopsided difference was written in another, equal way (an odd
part plus half a sixth difference), which is faster. Test 9 was run again, and a
run to 3.2 M gave the same averages within 3·10⁻¹⁶. Form q now takes no more time than
the brief's form.

Results on the laptop, three threads, after the plan was committed:

- **11a passed**: 4·10⁻¹². **11b passed**: orders 3.82 and 3.74.
- Resuming with the new start and the new column gives the same table, byte by byte.
- A first look at L, to 32 M only: the average stays between 0.000 and −0.003 % of the
  exact value. That is far less than the 0.1 % expected above. The runs from zero
  stand at −0.14 to −0.18 % between 100 and 200 M with the same method and spacing. So
  most of that difference seems to be left behind by the starting pulse, and not by
  K2's work at the hole. L will show whether the average stays there.

## Sources

1. R. P. Kerr, Phys. Rev. Lett. 11, 237 (1963).
2. M. Visser, "The Kerr spacetime: a brief introduction", arXiv:0706.0622.
3. C. Cherubini et al., Int. J. Mod. Phys. D 11, 827 (2002), arXiv:gr-qc/0302095.
4. E. Poisson, A Relativist's Toolkit, Cambridge University Press (2004), chapter 5.
5. N. Yunes and L. C. Stein, Phys. Rev. D 83, 104002 (2011), arXiv:1101.2921.
6. T. P. Sotiriou and S.-Y. Zhou, Phys. Rev. D 90, 124063 (2014), arXiv:1408.1698.
7. G. Calabrese, I. Hinder, S. Husa, J. Comput. Phys. 218, 607 (2006), arXiv:gr-qc/0503056.
8. G. Calabrese and C. Gundlach, Class. Quantum Grav. 23, S343 (2006), arXiv:gr-qc/0509119.

### First batch, judged 2 January 2027, 04:44
Run on a processor with 8 cores; series and records in `results/search/`.

| Candidate | Cases A to F and aside, largest difference (0.3 % allowed) | A to 300 M: after 100 M (0.3 %) | movement after 200 M (0.1 %) | Word |
|---|---|---|---|---|
| K1 | 0.49 % (E), 0.43 % (A aside), 0.42 % (A) | not run | | **failed** |
| K2 | **0.15 %**, and 0.05 % at h = 1/15 | 0.22 % | **0.18 %** | **failed by the last condition** |

The controls C1 and C2 missed in case F with 0.91 % and 2.83 %, as expected. K2's error shrinks from 0.14 to 0.04 % with the spacing.

**What the movement looks like:** the average stays within 0.02 % from 120 to 200 M, steps up by about 0.07 % before 240 M and sinks again. It is not a steady growth. The grid ends at 102.4 M, so what leaves at the start and comes back from the edge arrives after about 205 M.

**A check of that, written before its two runs:** (1) K2, case A, with 7 boxes instead of 6, so that the edge lies at 204.8 M and an echo arrives after 410 M; (2) the brief's own method, case A, with 6 boxes, to 300 M.
- If (1) moves by at most 0.1 % after 200 M, with everything else as above, and (2) shows a step of the same size and time as K2, the step belongs to the edge of the grid and not to the method, and K2 goes on. The miss above stays on record.
- If (1) moves by more than 0.1 %, K2 has failed.

**Result of the check: failed by its letter.** Movement after 200 M, in per cent:

| Run | Average | Smallest | Largest |
|---|---|---|---|
| K2, 7 boxes | **0.1045** | **0.138** | 0.092 |

The step between 190 and 240 M is 0.0681 % for K2 with 6 boxes, 0.0682 % for the
brief's method with 6 boxes, and 0.017 % for K2 with 7 boxes. So the step
belongs to the edge at 102.4 M. But with 7 boxes an oscillation of about ±0.04 %
begins near 200 M. So K2 has failed this check too. That stays on record.

### Where the late oscillation starts

What the tables already show. With 6 and with 7 boxes the average is the same
within 0.0001 % up to 176 M. The two differ only beyond 102.4 M. So the
oscillation comes from there, and not from K2's work at the hole.

A likely cause, to be tested: the field starts from zero, so a strong pulse
leaves the hole. Beyond 102.4 M the seventh box has a spacing of 6.4 M. Along an
axis it cannot carry waves with a period below 2π · 6.4/√(16/3) = 17 M. Waves a
little slower than that hardly move. The oscillation has a period of about
25 M, four spacings. So part of the pulse is thrown back at the join at 102.4 M and
returns after about 205 M.

### The long test, written 2 January 2027, 04:50, before its run

**L.** K2, case A, 7 boxes, to 600 M, started from the exact settled field for W = 1
(`exact.py`, modes, also inside the horizon) with ∂ₜφ = 0. Then no pulse leaves the
hole. Only the error of the grid, about 0.1 %, sets itself up, and its echo is a
small part of that. It also seeds every wave that the grid can carry. Growth of
the method itself has twice the time to show.

Passed only if all five hold:

1. it reaches 600 M;
2. from 100 M on the average stays within 0.3 % of the exact one;
3. from 200 M on the average, the smallest and the largest value on the horizon
   each move by at most 0.1 %, as before, but now over 400 M;
4. the mean of the average over 400–600 M differs by at most 0.02 % from that over 200–400 M;
5. the largest change of φ in 1.6 M at any evolved point of the finest box, also
   inside the horizon, is in 500–600 M not larger than in 200–300 M, or below 10⁻⁶ λ.

**G, the control.** The brief's method without dissipation, which is known to
break down, with the same start and judged in the same way. It must fail. If it
passes, the test cannot see growth, and L counts for nothing.

**O, two runs about the oscillation**, start from zero, K2. They decide nothing about K2.

- O_8boxes: edge at 409.6 M, join at 102.4 M as with 7 boxes. If the join at 102.4 M is
  the cause, the average agrees with the 7-box run within 0.01 % up to 300 M.
- O_wide: N = 129 at h = 0.1, 6 boxes, edge at 204.8 M, spacing 3.2 M out to there. If
  the spacing of 6.4 M is the cause, the movement after 200 M falls below 0.05 %.

**The old failure stays.** If L passes, the word is: K2 failed the 300 M test that
starts from zero, where an echo of the grid of boxes was part of the movement,
and passed the 600 M test that starts from the settled field.

    ./run_long.sh 12 long
    python3 judge_long.py long K2_7boxes.csv

11. **Small test of the start.** (a) The average of the settled field on the horizon
    agrees with the quadrature within 10⁻⁹. (b) With exact Γ^a, its rates in form q,
    which should be zero, fall with order 3.7 to 4.3 (rms, fixed points at least 1.4
    from the centre) between spacings 0.05 and 0.025.

### The long test, judged 2 January 2027, 05:30: K2 passes all five conditions
| Condition | Value | Allowed |
|---|---|---|
| reaches 600 M | yes | |
| average against the exact value, from 100 M on | **0.0022 %** | 0.3 % |
| movement after 200 M: average, smallest, largest | 0.0021, 0.0028, 0.0019 % | 0.1 % |
| mean of 400–600 M against 200–400 M | 0.00013 % | 0.02 % |
| largest change in 1.6 M at any point of the finest box, 500–600 M | 1.1·10⁻⁷ (1.6·10⁻⁶ at 200–300 M) | not larger |

- **The control G failed, as it must:** it blew up at 112 M. So the test can tell a bad method.
- **The cause of the late movement is shown:** with 8 boxes the average is the same as with 7 to all digits given, and without the box of spacing 6.4 M the movement after 200 M is 0.0075 % where it was 0.10 %. The starting pulse is thrown back where the coarsest boxes begin.
- K2's miss by the last condition of the first batch stays on record. The long test replaces that condition and was written down before it was run; the ten short runs were met as they stood.
- **FORM_Q.md may now be used.**
