#!/bin/bash
# The three visualisations of the Independent Verification pages (D40) from the runs of this folder:
#   roemer run --out OUT sgb_spinning_hair.toml; roemer run --out OUT proca_star_ps1.toml;
#   roemer run --out OUT boson_star_solitonic.toml
# then: benchmarks/runs/films/render.sh OUT [PYTHON]   (needs numpy, h5py, matplotlib; ffmpeg for MP4, else GIF)
set -e
OUT=${1:?the folder the runs wrote}
PY=${2:-python3}
TOOL=$(dirname "$0")/../../tools/render_film.py
EXT=$(command -v ffmpeg > /dev/null && echo mp4 || echo gif)
# scalar hair: through the spin axis and in the equatorial plane, near the hole and out to 13M
"$PY" "$TOOL" "$OUT/sgb_spinning_hair_fields_1.xmf" --panel phi:4 --panel phi:13 --panel alpha:4 \
  --title "scalar–Gauss–Bonnet, a = 0.7M, plane xz" --movie "$OUT/sgb_hair_xz.$EXT" --still "$OUT/sgb_hair_xz.png"
"$PY" "$TOOL" "$OUT/sgb_spinning_hair_fields_2.xmf" --panel phi:4 --panel phi:13 \
  --title "scalar–Gauss–Bonnet, a = 0.7M, plane xy" --movie "$OUT/sgb_hair_xy.$EXT" --still "$OUT/sgb_hair_xy.png"
# the Proca star: Re Φ turns, |Φ| stays
"$PY" "$TOOL" "$OUT/proca_star_ps1_fields.xmf" --panel phi_re:15:sym --panel phi_im:15:sym --panel abs_phi:15 \
  --symbol Φ --title "Proca star, ω = 0.95" --movie "$OUT/proca_star.$EXT" --still "$OUT/proca_star.png"
# the boson star: Re φ turns, |φ| stays
"$PY" "$TOOL" "$OUT/boson_star_solitonic_fields.xmf" --panel phi_re:6:sym --panel phi_im:6:sym --panel abs_phi:6 \
  --title "solitonic boson star, ω = 0.439" --movie "$OUT/boson_star.$EXT" --still "$OUT/boson_star.png"
