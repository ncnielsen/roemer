#!/bin/sh
# The judged runs, two at a time, one thread each. "today" has the solver's biased 4th-order stencils in its band.
cd "$(dirname "$0")" || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES=
{
for n in 24 36 48; do
  python3 judge_cube.py today today e1 biased - $n
  python3 judge_cube.py BL-biased B e1 biased 3,2 $n
  python3 judge_cube.py B-biased B e1 biased - $n
  python3 judge_cube.py C3e5 C3 e5 sbp - $n
done
} > ../results/cube_log.txt 2>&1 &
{
python3 judge_sphere.py
python3 scan.py 100 12,16 today:e1:biased B:e1:biased
LAYER=3,2 python3 scan.py 100 12,16 B:e1:biased
python3 scan.py 100 12,16 C3:e5:sbp
python3 scan.py 100 24 today:e1:biased
LAYER=3,2 python3 scan.py 100 24 B:e1:biased
for n in 24 36; do
  python3 judge_cube.py C1 C1 e1 sbp - $n
  python3 judge_cube.py BL-sbp B e1 sbp 3,2 $n
  python3 judge_cube.py B-sbp B e1 sbp - $n
done
} > ../results/sphere_scan_log.txt 2>&1 &
wait
