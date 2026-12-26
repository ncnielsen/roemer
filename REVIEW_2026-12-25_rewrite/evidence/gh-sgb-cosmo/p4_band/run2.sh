#!/bin/bash
cd <SCRATCH>/areas/gh-sgb-cosmo/p4_band
for sp in 0.0 0.7; do for m in as_is freeze_h exact; do RAYON_NUM_THREADS=1 nice ./probe4f mode=$m spin=$sp t=100 n=33 h=0.4 every=5 > b2_${m}_$sp.log 2>&1 & done; wait; done
