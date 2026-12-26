#!/bin/bash
# The second rental of four cards in one computer: the pair with covered horizons (PLAN.md), then the two cosmology runs
# (../../../verification/cosmology-fine-grid/PLAN.md), in order, without anybody watching.
#
#   run.sh FOLDER            on the computer with the four cards; goes on by itself when the connection is lost
#   run.sh FOLDER status     what is done; runs nothing
#   run.sh FOLDER stop       stops it; what is done stays
#   TRIAL=1 run.sh FOLDER    tries the script with small cases, the cards emulated on the processor
#
# The code is brought there as ../several_cards/run.sh says. HOURS (4.9): nothing goes on after that, counted from the first start.
# DOLLARS (8.76): an hour's price. In FOLDER: status, times.jsonl, computer.txt, logs/, runs/, and small.tar.gz with all but the checkpoints.
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd); root=$(cd "$here/../../.." && pwd); other=$here/../several_cards/run.sh
[ -n "${1:-}" ] || { sed -n '2,13p' "$0"; exit 2; }
mkdir -p "$1/logs" "$1/done" "$1/runs"; out=$(cd "$1" && pwd)
case ${2:-run} in
    status) cat "$out/status"; exit 0 ;;
    stop) p=$(cat "$out/pid" 2>/dev/null) && kill -TERM -- "-$p" && echo "stopped"; exit ;;
    run) flock -n "$out/lock" true || { echo "it is running already"; exit 1; }
        TRIAL=${TRIAL:-} setsid nohup bash "$here/run.sh" "$out" inside > "$out/logs/run.log" 2>&1 < /dev/null &
        echo "started"; exit 0 ;;
    inside) ;;
    *) exit 2 ;;
esac
exec 9> "$out/lock"; flock -n 9 || exit 1
echo $$ > "$out/pid"; trial=${TRIAL:-}
export DOLLARS=${DOLLARS:-8.76}
[ -s "$out/first" ] || date +%s > "$out/first"
first=$(cat "$out/first"); limit=$((first + $(awk -v h="${HOURS:-4.9}" 'BEGIN{print int(3600*h)}')))
# the same functions as in the first rental
for f in say now spent finish step stop_tree look nvrtc; do eval "$(awk -v f="$f" '$0 ~ "^"f"\\(\\)" {on=1} on {print} on && (/^}/ || (/\}$/ && $0 ~ "^"f"\\(\\)")) {exit}' "$other")"; done
collect() {
    ( cd "$out" && tar -czf small.new --exclude=checkpoints status computer.txt logs runs $([ -e times.jsonl ] && echo times.jsonl) 2>/dev/null; mv small.new small.tar.gz )
    return 0
}
trap 'say stopped "from outside"; collect; exit 130' TERM INT
build() {
    {
        command -v cc && command -v c++ && command -v curl && command -v python3 || { apt-get update && apt-get install -y build-essential curl python3; } || exit 1
        command -v cargo || curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y --profile minimal || exit 1
        [ -f "$HOME/.cargo/env" ] && . "$HOME/.cargo/env"
        nvrtc || exit 1
        cd "$root" || exit 1
        [ -s COMMIT ] && export ROEMER_GIT_COMMIT="$(cut -c1-12 COMMIT)"
        cargo build --release -p numerical-relativity-gpu $features --example decomposition_speed || exit 1
        cargo build --release -p roemer ${features:+--features numerical-relativity-gpu/emulate} || exit 1
        mkdir -p "$out/bin"; target=${CARGO_TARGET_DIR:-$root/target}
        cp "$target/release/examples/decomposition_speed" "$target/release/roemer" "$out/bin/" || exit 1
    } > "$out/logs/build.log" 2>&1
}
pair() { # PHASES CARDS
    "$out/bin/decomposition_speed" --layout "$layout" --phases "$1" --cards "$2" --paths blocks --steps 2 --no-parts --horizon --commit "$commit" --out "$out/times.jsonl" > "$out/logs/pair_$1_on_$2.log" 2>&1
}
universe() { ( cd "$out/runs" && exec "$out/bin/roemer" run --out "$out/runs" --gpus "$gpus" "$universes/$1.toml" ) > "$out/logs/$1.log" 2>&1; }

features=; layout=D; phases=0,1,2; gpus=4; universes=$root/verification/cosmology-fine-grid/runs; big=sigw_n512_a1e-2; small=sigw_n384_a1e-2
export TMPDIR=$out/tmp; mkdir -p "$TMPDIR"
if [ -n "$trial" ]; then
    features="--features emulate"; layout=Dtiny; phases=0; universes=$out/tiny; mkdir -p "$universes"; gpus=2; big=big; small=small
    for n in 12 16; do sed "s/^points = .*/points = $n/; s/^spacing = .*/spacing = $(python3 -c "import math; print(repr(2*math.pi/$n))")/; s/^k_star = .*/k_star = 2.0/; s/^a_zeta = .*/a_zeta = 1e-4/; s/^t_end = .*/t_end = 0.012/" "$root/verification/cosmology-fine-grid/runs/sigw_n512_a1e-2.toml" > "$universes/$([ $n = 16 ] && echo big || echo small).toml"; done
    export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES= RAYON_NUM_THREADS=2 NR_EMULATE_THREADS=2
fi
commit=$(cut -c1-12 "$root/COMMIT" 2>/dev/null || git -C "$root" rev-parse --short=12 HEAD); echo "$commit" > "$out/runs/COMMIT"
[ -e "$out/ended" ] && rm "$out/ended"
say start "commit $commit, until $(date -d "@$limit" '+%d %b %H:%M')${trial:+ (a trial)}"
step look 1 look; [ "$(cat "$out/done/look" 2>/dev/null)" = 0 ] || { rm -f "$out/done/look"; finish "the computer will not do (computer.txt): give it back" 1; }
step build 12 build; [ "$(cat "$out/done/build" 2>/dev/null)" = 0 ] || { rm -f "$out/done/build"; finish "the build failed (logs/build.log)" 1; }
[ -d "$root/gpu/.nvrtc/lib" ] && export LD_LIBRARY_PATH="$root/gpu/.nvrtc/lib:${LD_LIBRARY_PATH:-}"
[ -n "$trial" ] || export RAYON_NUM_THREADS=64
step pair4 30 pair "$phases" 4
step pair2 19 pair 0 2
step big 120 universe "$big"
step small 45 universe "$small"
finish "everything done: give the computer back"
