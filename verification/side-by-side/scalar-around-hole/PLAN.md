# Side by side: the scalar field of a hole, grown and settled

30 December 2026, before any run of the other code. The form is that of [the folder](../README.md).

## 1. Question
The Verification page has a failed row "The scalar field of a hole, grown and settled": a scalar field coupled to the Gauss–Bonnet curvature grows around a black hole, and its average over the horizon should settle at a known value. Criterion 9a of `verification/new-checks-0.16/PLAN.md` (commit ac928132) asks for 0.3 % at 100M. Roemer misses by 1.58 % for spin 0.5 and by 0.35 % without spin, at spacing 0.1M.
**Does another public code settle at the exact value?** No cause is named here.

## 2. The other code
**GRFolres** 5700231 (9 January 2025, BSD 3), its example `KerrBH4dST`, on GRChombo 37e6595 (16 April 2026, BSD 3) and Chombo 8684f2e (17 January 2023, its own BSD-like licence). Run as it is, with settings only. `build.sh` builds it with gcc, OpenMPI, HDF5 and PETSc. It worked at the first try on 30 December with gcc 11.4 and the GRChombo named above. It has not been tried with gcc 13, which Ubuntu 24.04 brings; the authors test with gcc 9 to 12, and `GCC=12` is provided for. If the newest GRChombo does not fit, the script takes the one of 9 January 2025 and records it.

**The three questions asked beforehand:**
- **Spin:** a setting, 0 and 0.5.
- **Boundary:** radiative (Sommerfeld), with the value far away as a setting.
- **Coupling:** ours is linear in the field; this example's is not, but a setting makes it so (section 3). Its examples with a linear coupling have no single spinning hole.

A second witness exists if one is wanted: Canuda's `canuda_edgb_dec` for the Einstein Toolkit. It has not been studied further.

## 3. The common problem
A hole of mass 1 with spin 0 or 0.5; a scalar field that is zero at the start and obeys □φ = −λ𝒢, with 𝒢 the Gauss–Bonnet curvature. The horizon average of φ/λ settles at 1.83333333/M² without spin and 1.76653519/M² with spin 0.5.

**The coupling by settings.** With both exponents at zero, the example's coupling is f′(Φ) = λ_GB Φ. We start Φ at 1 everywhere (`scalar_amplitude` 1, `scalar_width` 10⁸), hold it at 1 far away, and take λ_GB = 10⁻⁴. Then φ = Φ − 1 obeys □φ = −λ_GB (1 + φ)𝒢 and φ stays below 2·10⁻⁴. The departure from the linear coupling is therefore about 2 parts in 10⁴, a fifteenth of the 0.3 % asked for, and the effect on the hole is of order 10⁻⁸ in the metric.

**Grid:** outer faces at 102.4M as in Roemer, seven levels, finest spacing 0.05M and 0.0333M, mirror plane z = 0, step a quarter of the spacing, 4th order in space (matched).

## 4. Every difference that remains

| | GRFolres | Roemer | What it can do |
|---|---|---|---|
| start slice | Kerr in quasi-isotropic coordinates, a puncture | Kerr–Schild | **the way to the final value differs, the final value does not** |
| gauge | 1+log and Gamma driver; the slice moves for about 20M | that of the failed check | as above |
| inside of the hole | kept on the grid; the coupling is switched off where χ < 0.03 | cut out at 1.05M; coupling switched off between 1.3M and 1.7M | must not reach the horizon: checked by the least χ there (section 8) |
| horizon radius on the grid | about 0.5M at the start, 0.8M to 1M later | 1.87M (spin 0.5) | the horizon is smaller on the grid, so 0.05M there resembles 0.1M in Roemer |
| equations | modified CCZ4; the scalar acts back on the metric | that of the failed check | 10⁻⁸ |
| dissipation, damping | the example's: σ 2, κ₁ 2, κ₂ −0.1, η 0.5 | Roemer's | falls with the spacing |
| reading of the average | its horizon finder, our average (`tools/read_run.py`) | Roemer's finder | below 0.1 % of the area on a made-up exact horizon |

## 5. What has been seen already
No judged run has begun; the gate has run once (section 10). Roemer's numbers at 100M: spin 0.5 −1.58 % at 0.1M and +0.21 % at 0.067M; spin 0 −0.35 % at 0.1M.

## 6. The gate
`run.sh … gate`, spin 0.5, spacing 0.05M, to t = 1.6M. At the start the field on the horizon differs from its value far away by at most 10⁻⁴ in φ/λ and the area is within 0.2 % of the exact 46.90 M²; at the end the field is positive and below 2. This tells a wrong sign, factor or unit from a difference between the codes. The gate also gives the speed.

## 7. The runs

| Run | Spin | Finest spacing | Cell-steps to 160M | Core-hours | Memory, a guess |
|---|---|---|---|---|---|
| gate | 0.5 | 0.05M | 3·10⁷ | 0.6, measured | 2.3 GB |
| `a05_coarse`, `a00_coarse` | 0.5, 0 | 0.05M | 3.4·10⁹ each | 65 each | 2.3 GB |
| `a05_fine`, `a00_fine` | 0.5, 0 | 0.0333M | 1.7·10¹⁰ each | 330 each | 8 GB |
| `a05_coarse_6th` | 0.5 | 0.05M, 6th order, the example's own | 3.4·10⁹ | 65, if the 6th order costs no more | 2.3 GB |

**The hours rest on the gate:** 173 s on 12 processes, so about 1.4·10⁴ cell-steps a second on each core. In all about 850 core-hours. On 12 cores a coarse run takes about 5.5 hours and a fine one 28, if the fine grid runs at the same speed. The memory has not been measured.
**Order:** gate, `a05_coarse`, `a00_coarse`, then the two fine ones, then the own setting.

## 8. What is compared, and what decides
`tools/judge.py runs FOLDER`, tested on made-up data. **The failed row's criterion 9a, unchanged:** the horizon average at 100M is within 0.3 % of the exact value.
**9b is not applied.** It compares the way to the final value (at 40, 60 and 80M) with a curve that belongs to Kerr–Schild time; this code's time is another one. The differences are printed, not judged.

Three conditions for a run to count, fixed here:
- **Settled:** the average changes by at most 0.15 % of the exact value from 100M to 160M.
- **Horizon kept:** from 20M on its area stays within 1 % of the exact one.
- **Switch-off away from the horizon:** from 20M on the least χ on the horizon is at least 0.099, where the coupling is within 0.1 % of its full value.

| Word | Rule |
|---|---|
| **ours** | all four runs meet 9a |
| **alike** | both spins miss at the coarse spacing with Roemer's sign and between half and twice its error at 0.1M |
| **not decided** | anything else, or a run does not count |

**Prediction:** none; no cause is named before the other code has run.
**Not concluded:** anything about the approach to the final value, or about strong coupling.

## 9. Stopping rules
Watchdog: `HOURS`, set to three times what the gate's speed gives (on 12 cores 17 for a coarse run and 84 for a fine one). If the gate gives more than 100 core-hours for one coarse run, the fine runs wait for the Author. The finder stops the run at its first failure, and the run then does not count. No setting is changed after `a05_coarse` has started. A stopped run goes on from its saved state, written every 20M.

## 10. The first gate, 30 December, and a mistake of ours in reading it
**The gate failed at first, because our reader took the wrong columns.** It gave an area of 0.176 M² where 46.90 is exact, and a field of −17/M² at the start where it should be zero. `read_run.py` expected the fields in the order of the setting `AH_extra_vars`, with φ second. GRFolres writes them in its own order, with φ last, so the reader took a component of the metric for φ. The settings, the other code and its horizon finder were not at fault: the finder's own area was 46.888 at the start, and its spin 0.500.

**Corrected before any judged run had begun;** no criterion and no setting was changed. The reader now finds the columns by the names in the file's first line. It also stops if its area differs from the finder's own by more than 1 %, which is a guard and not a criterion. The made-up files of the tests had the same wrong order as the reader; they now have the order of the real ones, and four tests cover the order, the area, unknown columns and outputs without a horizon.

**The same output, read again, passes the gate:**

| Time | Average of φ/λ on the horizon, 1/M² | Area, M² |
|---|---|---|
| 0 | 0 | 46.8882 |
| 0.8M | 0.0153 | 46.8896 |
| 1.6M | 0.0741 | 46.8898 |

The exact area is 46.8983.
