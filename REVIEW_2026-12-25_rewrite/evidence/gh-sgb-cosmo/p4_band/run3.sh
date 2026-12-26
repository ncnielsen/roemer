#!/bin/bash
cd <SCRATCH>/areas/gh-sgb-cosmo/p4_band
export RAYON_NUM_THREADS=1
xargs -P 3 -I{} nice bash -c '{} 2>&1' < queue.txt
echo done > run3.done
