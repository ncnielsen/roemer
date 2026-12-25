# Scalar-induced gravitational waves in full GR (0.11 frontier reproduction)

Reproduction of Ning, Zeng, Cai & Wang 2026 (Letter arXiv:2612.13329, companion arXiv:2612.13345) with the
`cosmology` module (guide chapter "Cosmology"). Run files in `runs/`: the papers' production parameters (SM Eq. S17)
at N = 256 (15.7 GB, on a 24 GB card) and N = 512 (121 GB on the GPU: an H200).

    roemer check runs/sigw_n256_a1e-6.toml
    roemer run --out results runs/sigw_n256_a1e-6.toml

The spectra are the series `gw_spectrum` (metric estimator), `gw_spectrum_at` (Ã_ij) and `gw_spectrum_k` in the
output file. The realization-matched second-order reference is `numerical_relativity::spacetime::cosmology::second_order`.

**The comparison with the paper is not judged yet** (the Author, 24 December 2026, D90): after a miss against the paper's curves for the
same grid the criterion was changed to its finest curves, with the first results known. It was called passed from 20 to 24 December. A
run at an amplitude nobody here has computed decides, its method and criteria fixed before the run.

In order: the first runs (19 December) passed against the same-grid curves. A correction of our code then moved the weak waves nearer to
second-order theory and both amplitudes nearer to the finest curves, and at 10⁻³ made the peak miss the same-grid curve. Two new runs
meet the new criterion.

## Comparison with the paper at N = 256 (D33)

Fig. S2 of the Letter's Supplemental Material shows full-GR spectra at N = 256, 512 and 1024 for A_ζ = 10⁻⁶ and 10⁻³,
so the 256³ runs are compared at the same resolution. `reference/fig_s2.csv` holds those curves, read from the PDF's
vector graphics by `analysis/extract_fig_s2.py` (the shells fall on k/k⋆ = m/20 to 1.2 × 10⁻⁴).

Criterion, fixed before the runs (D26): the dominant peak lies in the paper's shell, k/k⋆ = 1.15, and its height agrees
with the paper's N = 256 curve within the paper's own spread between N = 256 and 1024 (10.1 % at 10⁻⁶, 7.5 % at 10⁻³).
The paper's random realization is not published, so single shells also differ by the sample variance.

**Result (19 Dec 2026, RTX 4090, 3871 s and 3680 s): passed at both amplitudes.** At k⋆τ = 40π:

| A_ζ | | peak k/k⋆ | peak Ω_GW/A_ζ² | E(3k⋆) |
|---|---|---|---|---|
| 10⁻⁶ | Roemer, N = 256 | 1.15 | 2.863 | 0.995 |
| | paper, N = 256 | 1.15 | 2.853 | 0.992 |
| | paper, N = 1024 | 1.15 | 2.591 | 0.887 |
| | difference at N = 256 (allowed at the peak) | | +0.33 % (10.1 %) | +0.3 % |
| 10⁻³ | Roemer, N = 256 | 1.15 | 2.471 | 0.881 |
| | paper, N = 256 | 1.15 | 2.490 | 0.927 |
| | paper, N = 1024 | 1.15 | 2.316 | 0.867 |
| | difference at N = 256 (allowed at the peak) | | −0.75 % (7.5 %) | −5.0 % |

E(3k⋆) is the integral over ln k up to 3k⋆; no criterion was set for it. At 10⁻⁶ the shells from k/k⋆ = 0.95 to 1.35 agree within
3.2 %; at 10⁻³ those beside the peak are up to 12 % below the paper's N = 256 curve, which accounts for the lower E, and
closer to its N = 512 and 1024 curves. The cause is not established (the realizations differ). Every shell:
`reference/comparison_n256.csv`.

**Repeated 20 Dec 2026 with the metric's consistent face values (0.11; guide, test K4), RTX 4090, 4351 s and 3707 s: passed at 10⁻⁶, missed at 10⁻³.**

| A_ζ | peak Ω_GW/A_ζ² before | now | paper, N = 256 | difference | allowed | | paper, N = 1024 | difference |
|---|---|---|---|---|---|---|---|---|
| 10⁻⁶ | 2.863 | 2.572 | 2.853 | −9.9 % | 10.1 % | passed | 2.591 | −0.7 % |
| 10⁻³ | 2.471 | 2.239 | 2.490 | −10.1 % | 7.5 % | **missed** | 2.316 | −3.3 % |

E(3k⋆) is now 0.908 (10⁻⁶) and 0.820 (10⁻³). Against second-order theory for the same field the peak at 10⁻⁶ is 1.6 % low (9.6 % high before), so the earlier agreement
with the paper's N = 256 curve was largely a shared error of the grid. The criterion was not changed. Every shell: `reference/comparison_n256_face.csv`. The tables above and below are
the runs before the change.

## The new criterion (release 0.11)

Decided by the Author on 20 December 2026, after the miss above and before the runs it judges. The curves of the paper at N = 256 carry an error of the
grid that the corrected code no longer shares, so they are the wrong reference; its curves at N = 1024 are the
best published ones.

- Reference: the paper's N = 1024 curves of Fig. S2, peak 2.591 at A_ζ = 10⁻⁶ and 2.316 at 10⁻³.
- Measured: the largest Ω_GW/A_ζ² over the shells at k⋆τ = 40π (metric estimator), N = 256, in **new** runs with another random field:
  `runs/sigw_n256_a1e-6_seed2.toml` and `runs/sigw_n256_a1e-3_seed2.toml` (seed 2; the runs above have seed 1). Nothing else changed.
- Passed if the height is within 10.1 % (10⁻⁶) and 7.5 % (10⁻³), the tolerances unchanged, with the peak in the paper's shell
  k/k⋆ = 1.15. One seed, no second try.
- The runs with seed 1 do not count for it. They were known to lie 0.7 % and 3.3 % below these curves when the criterion was chosen. Their miss
  against the N = 256 curve stays.

**Result: both runs meet the new criterion; not judged yet (D90)** (20 December 2026, RTX 4090, git a7668a5, about 65 minutes each; peaks in the shell k/k⋆ = 1.15).

| A_ζ | Peak (seed 2) | Paper, N = 1024 | Difference | Allowed | | Against the paper's N = 256 (old criterion) |
|---|---|---|---|---|---|---|
| 10⁻⁶ | 2.539 | 2.591 | −2.0 % | 10.1 % | met | 2.853: −11.0 %, would miss |
| 10⁻³ | 2.209 | 2.316 | −4.6 % | 7.5 % | met | 2.490: −11.3 %, would miss |

All four runs (seed 1: −0.7 % and −3.3 %) lie below the finest curves; whether that is chance, our grid or a small bias is open.

## Against second-order theory

For the same random field on the same grid (`sigw_second_order 256 1`, about 6 hours on the CPU; all shells in
`reference/second_order_n256.csv`): the theory's peak is 2.613 at k/k⋆ = 1.15, E(3k⋆) = 0.879.

| A_ζ | R_p = peak / second-order peak | R_E = E / second-order E |
|---|---|---|
| 10⁻⁶ | 1.096 | 1.132 |
| 10⁻³ | 0.946 | 1.003 |

At 10⁻⁶ the theory should hold, so we read the excess of 9.6 % as the grid's error at N = 256: the paper's curves at this amplitude
fall from 2.853 (N = 256) to 2.591 (N = 1024), within 0.8 % of our second-order peak (for another realization). We have not run a finer
grid ourselves. The ratios at 10⁻³ contain the same kind of error and are not a measurement of the suppression by themselves; relative to
10⁻⁶, on the same grid and field, the peak is lower by 13.7 % (paper, N = 256: 12.7 %).

    cargo run --release -p numerical-relativity --example sigw_second_order -- 256 1 > second_order_n256.csv
    cargo run --release -p numerical-relativity --example sigw_compare -- RUN.h5 1e-6 second_order_n256.csv reference/fig_s2.csv

## Visualisation

`tools/render_film.py` draws the plane z = L/2 of the visualisation run `runs/sigw_n256_a1e-3_film.toml` (on branch
`feat/cosmology-fields`: the judged run `sigw_n256_a1e-3_seed2.toml` with a `fields` observer, its spectra equal bit
for bit): the density contrast δ left on a fixed scale (±0.25), the wave component h_xy^TT right, and below them the
spectrum Ω_GW(k)/A_ζ² measured so far. The waves' r.m.s. falls by about 14 from k⋆τ ≈ 6 to the end, so the scale
of h steps down with them (±2×10⁻³ to ±10⁻⁴, four steps, each marked in yellow); each panel is the whole box,
L = 2π (comoving), with a bar of 2π/k⋆. Clock: k⋆τ and the scale factor. 201 outputs, about 29 s. From the
repository root, with h5py, numpy, matplotlib, Pillow and ffmpeg:

```sh
python3 verification/scalar-induced-gw/tools/render_film.py OUT RUN.h5                    # OUT.mp4, OUT.webm, OUT_poster.png/.webp
python3 verification/scalar-induced-gw/tools/render_film.py OUT RUN.h5 --stills 0.33 6.28  # single pictures only (times τ)
```

RUN.h5 is the run's output file; the planes are read from `RUN_fields/NNNNNN.h5` beside it (or `--fields DIR`).
