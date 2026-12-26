#!/bin/bash
cd <SCRATCH>/areas/gh-sgb-cosmo; rm -f run4.done
export RAYON_NUM_THREADS=1
xargs -P 3 -d '\n' -I{} nice bash -c '{} 2>&1' < queue4.txt
echo done > run4.done
