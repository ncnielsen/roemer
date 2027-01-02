# Note for the implementer: a scalar field on a hole with form q and lopsided differences

**Use this only if the long test L in `README.md` is passed.** It comes from
published equations and from the program in this folder alone. The writer has read
no other program. Sources are numbered as in `README.md`.

## Scope

A linear scalar field φ with a given source S on a **fixed** metric in Kerr–Schild
form, on nested cubic boxes, with a cut-out inside the horizon: □φ + S = 0, here
S = λ𝒢. Tried for spins 0, 0.5 and 0.6 and spacings 0.1 M and 1/15 M. A moving hole, a
metric that evolves, and a field that acts back were not tried.

## Equations

Lapse α, shift βⁱ, metric of the slice γ_ij, with inverse γ^ij:
g^tt = −1/α², g^ti = βⁱ/α², g^ij = γ^ij − βⁱβʲ/α².

The second variable is **q = ∂ₜφ − βⁱ∂ᵢφ**. For a metric that does not depend on time:

    ∂ₜφ = q + βⁱ∂ᵢφ
    ∂ₜq = βⁱ∂ᵢq + α² [ γ^ij ∂ᵢ∂ⱼφ − Γᵗ ∂ₜφ − Γⁱ ∂ᵢφ + S ] + βʲ(∂ⱼβⁱ) ∂ᵢφ

Here Γ^a = g^bc Γ^a_bc, and ∂ₜφ in the bracket is the full right side of the first line,
without dissipation. If the shift depends on time, a term −(∂ₜβⁱ)∂ᵢφ must be added to
∂ₜq. That case was not tried.

For Kerr–Schild, with M = 1, h₂ = 2r/Σ, Σ = r² + a²z²/r², and l as in `README.md`:

    α² = 1/(1 + h₂),  βⁱ = h₂ lⁱ/(1 + h₂),  γ^ij = δ^ij − h₂ lⁱlʲ/(1 + h₂)
    Γᵗ = −2/Σ,  Γⁱ = 2 lⁱ/Σ
    βʲ∂ⱼβⁱ = lⁱ h₂ h₂′/(1 + h₂)³,  h₂′ = lʲ∂ⱼh₂ = 2/Σ − 4r²/Σ²

If ∂ₜφ is wanted, form it from q. Starting data given as ∂ₜφ must be turned into q.

**Why q.** The second differences now carry γ^ij, which is positive everywhere. In the
form with p = ∂ₜφ they carry g^ij, which changes its sign at the horizon, and short
waves grow unless an extra term is added [7, 8]. **That extra shift term, built
from sixth differences of φ, is not used with form q.**

## Differences

Spacing h. All of fourth order.

| Where | Difference |
|---|---|
| βⁱ∂ᵢφ in ∂ₜφ, and βⁱ∂ᵢq in ∂ₜq | **lopsided**, below |
| ∂ᵢφ with Γⁱ and with βʲ∂ⱼβⁱ | centred (1, −8, 0, 8, −1)/12h |
| ∂ᵢ∂ᵢφ | centred (−1, 16, −30, 16, −1)/12h² |
| ∂ᵢ∂ⱼφ, i ≠ j | product of two centred first differences |
| dissipation on φ and q | σ/(64h) × (1, −6, 15, −20, 15, −6, 1), summed over the axes, σ = 0.5 |

**The lopsided difference.** Along each axis, by the sign of βⁱ at the point:

    βⁱ > 0:  (−3, −10, 18, −6, 1)/12h    at offsets −1, 0, 1, 2, 3
    βⁱ < 0:  (−1, 6, −18, 10, 3)/12h     at offsets −3, −2, −1, 0, 1

With ∂ₜφ = +βⁱ∂ᵢφ and βⁱ pointing outwards, most points lie outwards, where the signal
comes from. **The wrong side is unstable**, so check the sign convention of the shift first.

An equal form without a branch, which is faster. With dₙ = v(+n) − v(−n) and δ⁶ the
sixth difference above:

    12h βⁱ∂ᵢv = Σᵢ [ βⁱ (10.5 d₁ − 3 d₂ + 0.5 d₃) + 0.5 |βⁱ| δᵢ⁶v ]

It is used at every evolved point, in every box, also outside the horizon. It reaches
three points to each side, as the dissipation does.

## Source

No switch-off: W = 1 down to the cut-out. The source must be finite and smooth at
all evolved points. For the Gauss–Bonnet source this holds outside a sphere of 0.95 M
for spins up to 0.6. With a switch-off zone at 1.3–1.7 M the same method missed the
limit (0.49 %; candidate K1).

## At the cut-out

1. Points with x² + y² + z² < r_c² are not evolved and never read. Used here: r_c = 1.05 M,
   and 0.95 M in case E. The cut-out must lie wholly between the two horizons.
2. A point that lacks one of three evolved points on some side along some axis
   **copies** the whole rates of φ and q, dissipation included. The source is the first
   point that has them all, in steps of s, at most four. s is +1 or −1, outwards, along
   each axis that lacks points, and 0 along the others.
3. All other points use the differences above. Only mixed differences can still
   touch the cut-out there. The outer difference (along the first axis of xy, xz, yz)
   is centred. Each inner one uses **the stencil of its own point**, by the unbroken
   row of evolved points on each side of it:
   - two or more on both sides: centred;
   - one on one side: (−3, −10, 18, −6, 1)/12h at −1…3, mirrored for the other side;
   - none on one side: (−25, 48, −36, 16, −3)/12h at 0…4, mirrored for the other side.

## Time and boxes, as used here

RK4, step h/4 in each box. A scan of sampled waves (`leak.py`) finds no growth at this
step for h₂ up to 2.7 and σ = 0.5. Larger steps were not scanned. The smaller box gets its
three outermost points by cubic interpolation in space and a parabola in time.

## Limits

- Of an error made at the cut-out (r = 0.9) about 0.14 % reaches the horizon at h = 0.1;
  from r = 1.5 it is 17 % (`leak.py`, frozen coefficients, spin 0.6). So nothing unresolved
  may sit within a few points of the horizon.
- There must be enough points between cut-out and horizon. Here the smallest number was about
  seven. Fewer were not tried. At higher spin the room between the horizons shrinks.
- The remaining error at h = 0.1 was up to 0.15 %, and up to 0.05 % at h = 1/15.
- The field started from zero still moves by about 0.05 % at 100 M without spin.
- Started from the exact settled field, the average stayed within 0.003 % of the exact
  value to 32 M at h = 0.1. So much of the 0.15 % above seems to come from the starting
  pulse. That is a short run; the long test decides.
- Echoes from the edge and from the joins of the boxes change the average by up to
  about 0.07 %. They belong to the boxes, not to form q. The cause is still under test.
- Fully one-sided differences 0…4 for the shift leak less but are unstable.
- More dissipation than σ = 0.5 inside the horizon makes the leak larger.

## Tests, with criteria to keep

| Test | Criterion |
|---|---|
| Plane waves for φ and ∂ₜφ on the metric with a = 0.6, h = 0.05 and 0.025 | rms error of both rates falls with order 3.7–4.3 at fixed points at least 1.4 M from the centre |
| The same at points whose mixed differences would touch the cut-out, h = 0.1 to 0.025 | order 3 or better |
| Cut-out filled with NaN instead of zeros | evolved points the same bit by bit |
| Sign of the lopsided difference (not in `tests.py`) | with β reversed in a flat test, the mirrored stencil is chosen |
| No spin, r_c = 1.05, h = 0.1, at 40 M against the radial equation (`radial.py`) | average on the horizon within 0.3 % |
| Spins 0.5 and 0.6, at 100 M: r_c = 1.05 and 0.95, points on the centre and half a spacing aside, h = 0.1 and 1/15 | average within 0.3 % of the exact value, in every run |
| The long test L of `README.md`, 600 M from the settled field | its five conditions |
| The control G, no dissipation in the form with p | fails the same long test |

Exact averages φ/λ, weighted with the area of the horizon: 1.83333333 without spin,
1.76653519 for 0.5, 1.71623975 for 0.6 (`exact.py`, two methods).
