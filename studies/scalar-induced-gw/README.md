# Scalar-induced gravitational waves in full GR (0.11 frontier study)

Reproduction of Ning, Zeng, Cai & Wang 2026 (Letter arXiv:2612.13329, companion arXiv:2612.13345) with the
`cosmology` module (guide chapter "Cosmology"). Run files in `runs/`: the papers' production parameters (SM Eq. S17)
at N = 256 (in core on a 24 GB card, 15.7 GB) and N = 512 (121 GB on the GPU: an H200).

    roemer check runs/sigw_n256_a1e-6.toml
    roemer run --out results runs/sigw_n256_a1e-6.toml

The spectra are the series `gw_spectrum` (metric estimator), `gw_spectrum_at` (Ã_ij) and `gw_spectrum_k` in the
output file. The realization-matched second-order reference is `numerical_relativity::cosmology::second_order`.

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
`reference/comparison_n256.csv`. The comparison with the realization-matched second-order reference at N = 256 is still
to come (it is being computed).

    cargo run --release -p numerical-relativity --example sigw_second_order -- 256 1 > second_order_n256.csv
    cargo run --release -p numerical-relativity --example sigw_compare -- RUN.h5 1e-6 second_order_n256.csv reference/fig_s2.csv
