#!/bin/bash
cd <SCRATCH>/areas/gh-sgb-cosmo/p4_band
for m in as_is freeze_h exact; do RAYON_NUM_THREADS=1 nice ./probe4 mode=$m t=12 n=33 h=0.4 every=2 > band_$m.log 2>&1 & done
wait
