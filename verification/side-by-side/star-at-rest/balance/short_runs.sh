export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= RAYON_NUM_THREADS=1
one() { m=$1; h=$2; r=$3; f=$4; c=$5; n=${m}_${h}_${r}_${f}_$c; [ -s $n.done ] || { rm -f $n.*; nice -n 19 ./prog $n mode=$m h=$h half=12 t=50 every=1 until=50 fine=5 coarse=50 rec=$r face=$f coldk=$c ck=1000 > $n.log 2>&1 && touch $n.done && echo ok > $n.done; }; }
export -f one
{ for h in 0.5 0.25; do for m in cowling coupled; do for o in "mc mean 0" "mc four_point 0" "mc mean 100" "mc four_point 100" "wenoz mean 0" "wenoz four_point 0"; do echo $m $h $o; done; done; done; } | xargs -P 3 -L 1 bash -c 'one "$@"' _
