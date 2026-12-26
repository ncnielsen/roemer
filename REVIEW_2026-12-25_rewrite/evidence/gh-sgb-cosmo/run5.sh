#!/bin/bash
cd <SCRATCH>/areas/gh-sgb-cosmo; rm -f run5.done
export RAYON_NUM_THREADS=1
xargs -P 2 -d '\n' -I{} nice bash -c '{} 2>&1' < queue5.txt
echo done > run5.done
