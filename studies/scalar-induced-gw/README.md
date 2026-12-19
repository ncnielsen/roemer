# Scalar-induced gravitational waves in full GR (0.11 frontier study)

Reproduction of Ning, Zeng, Cai & Wang 2026 (Letter arXiv:2612.13329, companion arXiv:2612.13345) with the
`cosmology` module (guide chapter "Cosmology"). Run files in `runs/`: the papers' production parameters (SM Eq. S17)
at N = 256 (in core on a 24 GB card, 15.7 GB) and N = 512 (121 GB on the GPU: an H200).

    roemer check runs/sigw_n256_a1e-6.toml
    roemer run --out results runs/sigw_n256_a1e-6.toml

The spectra are the series `gw_spectrum` (metric estimator), `gw_spectrum_at` (Ã_ij) and `gw_spectrum_k` in the
output file. The realization-matched second-order reference is `numerical_relativity::cosmology::second_order`.
