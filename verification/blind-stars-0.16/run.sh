#!/bin/bash
# run.sh FOLDER: the two stars of reference/inputs.csv, each with the steps 0.001 and 0.0005, on the processor (PLAN.md). FOLDER lies outside the repository.
# It reads the inputs only, never reference/table.csv. It refuses if a criterion, the solver or the reference is not committed, if the reference was not
# committed after the criteria, or if FOLDER already holds a run. Then: python3 judge.py FOLDER
set -e
here=$(cd "$(dirname "$0")" && pwd); top=$(cd "$here/../.." && pwd); d=verification/blind-stars-0.16
[ -n "$1" ] || { echo "usage: run.sh FOLDER"; exit 1; }
criteria="$d/PLAN.md $d/judge.py $d/test_judge.py $d/run.sh $d/get_table.py solver Cargo.toml Cargo.lock"
cd "$top"
changed=$(git status --porcelain -- $criteria "$d/reference")
[ -z "$changed" ] || { echo "not committed, so nothing is run:"; echo "$changed"; exit 1; }
last=$(git log -1 --format=%H -- $criteria); first=$(git log --diff-filter=A --format=%H -- "$d/reference/table.csv" | tail -1)
[ -n "$first" ] || { echo "no reference: run get_table.py and commit it"; exit 1; }
[ "$last" != "$first" ] && git merge-base --is-ancestor "$last" "$first" || { echo "a criterion or the solver was changed after the table was copied: nothing is run"; exit 1; }
[ ! -e "$1" ] || { echo "$1 exists: every star is computed once; use a new folder and say why"; exit 1; }
export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES=
nice cargo build --release -j "${JOBS:-2}" -p numerical-relativity --example blind_thin_wall
mkdir -p "$1"; git log -1 --format='%H %cI' > "$1/commit"; date -Is > "$1/started"
tail -n +2 "$d/reference/inputs.csv" | while IFS=, read -r model sigma0 a; do
  for dr in 0.001 0.0005; do
    f="$1/${model}_$dr.csv"
    if nice "${CARGO_TARGET_DIR:-$top/target}/release/examples/blind_thin_wall" "$sigma0" "$a" "$dr" > "$f.part" 2> "$f.err"; then mv "$f.part" "$f"; else echo "no star: $f.err"; fi
  done
done
(cd "$1" && sha256sum -- *.csv* > SHA256SUMS); date -Is > "$1/ended"; echo "ended; store $1, then: python3 $here/judge.py $1"
