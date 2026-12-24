#!/bin/bash
# NRPy's own example groovy_TOV_BSSN.py with other settings (PLAN.md, section 2): settings.sh NRPY_FOLDER OUT_FOLDER POINTS [PUSH]
# POINTS: radial points to r = 40. PUSH: the evolved gas law's K is 100 (1 + PUSH), the star is solved with K = 100.
set -eu
SRC=$1/nrpy/examples/groovy_TOV_BSSN.py; OUT=$2; N=$3; PUSH=${4:-0}
mkdir -p "$OUT"
sed -e 's/^rho_baryon_central = .*/rho_baryon_central = 7.993e-3/' -e 's/^grid_physical_size = .*/grid_physical_size = 40.0/' \
    -e 's/^t_final = .*/t_final = 1000.0/' -e 's/^diagnostics_output_every = .*/diagnostics_output_every = 0.5/' \
    -e 's/^default_checkpoint_every = .*/default_checkpoint_every = 1.0e9/' -e "s/\"Spherical\": \[100, 2, 2\]/\"Spherical\": [$N, 2, 2]/" \
    -e "s/const double k_ppoly0 = {K_poly_tab0};/const double k_ppoly0 = {K_poly_tab0 * (1 + $PUSH)!r};/" "$SRC" > "$OUT/example.py"
diff "$SRC" "$OUT/example.py" > "$OUT/settings.diff" || true
cat "$OUT/settings.diff"
