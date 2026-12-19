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

    cargo run --release -p numerical-relativity --example sigw_second_order -- 256 1 > second_order_n256.csv
    cargo run --release -p numerical-relativity --example sigw_compare -- RUN.h5 1e-6 second_order_n256.csv reference/fig_s2.csv
