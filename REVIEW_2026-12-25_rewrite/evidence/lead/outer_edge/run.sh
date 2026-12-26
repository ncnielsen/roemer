#!/bin/bash
# The project's own star example with four rules at the outer edge; two at a time.
S=<SCRATCH>; E=$S/target_star/release/examples/star_side_by_side; cd $S/areas/lead/outer_edge
one() { b=$1; [ -f bc_$b.done ] || { RAYON_NUM_THREADS=1 nice -n 8 $E bc_$b h=1 half=24 t=400 every=5 bc=$b fine=400 until=0 coarse=400 ck=5 > bc_$b.log 2>&1 && touch bc_$b.done; }; }
export -f one; export S E
one 1 & one none & wait; one 2 & one 3 & wait; one 1.5 & wait
