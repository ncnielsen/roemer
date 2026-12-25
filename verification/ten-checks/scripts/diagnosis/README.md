Programs of `../../DIAGNOSIS.md`. ROOT = a work folder with `ten_checks_diagnosis` (the built example), `scripts/` (these files, `../panels.py`, `../svg.py`), `out/`, and
`papers/` (arXiv sources of 1111.2177 and 1810.12346 unpacked as `src_NUMBER`; the figures `gowdy_Linf_error_gzz_{expand,contract}.pdf` turned into `gzz_*.svg` with `pdftocairo -svg`).

- `run.sh jobs_*.txt`: the runs (three at a time). `cmp7.py JOBS`, `cmp8.py`, `stiff.py`: rows 7 and 8 against the curves of the paper. `cmpA.py 'out/...' REFERENCE EVERY`: the lapse against the independent solution.
- `slicing.py A N T`, `shock.py A N T C EVERY`: 1+log slicing of flat space, written without the solver; steepening. `linear_driver.py`: linear theory of lapse and driver.
- `eps.py`, `fig8.py`, `match8.py`: the curves of Cao & Hilditch's Fig. 8 as numbers, and the closest times of our runs (`dump=` profiles at every 0.1, files `out/P_*`).
- `singular.py`, `lapse_reference.py`: when the wave becomes singular, and the independent reference solutions of the new checks.
- `jobs_part2.txt`, `jobs_part3.txt`, `jobs_floor.txt`, `jobs_theta.txt`, `jobs_rho8.txt`: the runs of `../../plan_repairs.md`. `judge_part2.py OUT REFERENCES`, `judge_part3.py OUT`, `judge_rho8.py OUT REFERENCES [shifted]`, `judge_damping.py H5DUMP OUT` judge its marks (H5DUMP: the solver's example `h5dump`).
