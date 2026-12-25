#!/bin/bash
# The emulated GPU tests with an address checker in the kernels: it names every read or write outside a buffer. A test
# compares results, so it does not see a read past the end whose value is not used.
#
#   tools/memory-check.sh FOLDER COMMIT [FILTER]
#
# FOLDER   a new or empty folder with room for a build (some GB); everything is written there
# COMMIT   the commit to check; it is taken out of this repository into FOLDER/src
# FILTER   only the tests whose name contains this text (to try the script; the summary says so)
#
# The kernels are compiled by the system's g++ while the tests run (gpu/src/emulate.rs). A g++ put first in PATH adds
# -fsanitize=address, and the checker's library is loaded before each test. Every test that is not ignored runs in a
# process of its own. No graphics card is used. Needs cargo, git, python3, nm and g++ with libasan.
#
# JOBS (5) tests at once, THREADS (4) for each, BUILD_JOBS (4) for the build, TEST_LIMIT (5400) seconds for one test.
# CARGO_TARGET_DIR: another folder for the build.
#
# Written: results.tsv (a line per test), logs/, reports/ (what the checker found), summary.log. The last line printed is
# the one for the test record; benchmarks/tools/release_record.py can read summary.log.
# Exit code: 0 every test passed and nothing was found; 1 a test failed or something was found; 2 the check could not be
# made (wrong arguments, no build, no test, or the checker was not in the kernels).
set -uo pipefail
stop() { echo "memory-check: $*" >&2; exit 2; }
[ $# -ge 2 ] && [ $# -le 3 ] || { sed -n '2,21p' "$0" | sed 's/^# \{0,1\}//'; exit 2; }
repo=$(cd "$(dirname "$0")/.." && git rev-parse --show-toplevel) || stop "not in a git repository"
commit=$(git -C "$repo" rev-parse --verify --quiet "$2^{commit}") || stop "no such commit: $2"
filter=${3:-}
mkdir -p "$1" && dir=$(cd "$1" && pwd) || stop "cannot make the folder $1"
[ -z "$(ls -A "$dir")" ] || stop "$dir is not empty"
case $dir in *[[:space:]]*) stop "the folder's name must not have a space" ;; esac
for p in cargo git python3 nm g++; do command -v $p >/dev/null || stop "$p is missing"; done
gxx=$(command -v g++)
asan=$("$gxx" -print-file-name=libasan.so); [ -f "$asan" ] || stop "g++ has no libasan"
jobs=${JOBS:-5}; export RAYON_NUM_THREADS=${THREADS:-4} NR_EMULATE_THREADS=${THREADS:-4} LIMIT=${TEST_LIMIT:-5400}
export CUDA_VISIBLE_DEVICES= HIP_VISIBLE_DEVICES=
unset NR_REQUIRE_GPU NR_EMULATE_FLAGS
mkdir "$dir/bin" "$dir/tmp" "$dir/logs" "$dir/reports"

# the wrapper, and a control: a program that reads past its buffer must be stopped by it
printf '#!/bin/sh\nexec %s -fsanitize=address -fno-omit-frame-pointer -g1 "$@"\n' "$gxx" > "$dir/bin/g++"; chmod +x "$dir/bin/g++"
cat > "$dir/tmp/control.cpp" <<'CPP'
#include <cstdlib>
int main(int n, char **) { volatile double *a = (double *)malloc(8 * sizeof(double)); a[n] = 1; return a[n + 7] == a[n]; }
CPP
"$dir/bin/g++" -O2 -o "$dir/tmp/control" "$dir/tmp/control.cpp" || stop "the checker does not compile"
ASAN_OPTIONS=detect_leaks=0 "$dir/tmp/control" 2> "$dir/tmp/control.txt"
grep -q heap-buffer-overflow "$dir/tmp/control.txt" || stop "the checker does not see a read past the end of a buffer"

# the build, without the checker
git clone -q --shared --no-checkout "$repo" "$dir/src" && git -C "$dir/src" checkout -q --detach "$commit" || stop "cannot take out $commit"
cd "$dir/src" || exit 2
export CARGO_TARGET_DIR=${CARGO_TARGET_DIR:-$dir/target} ROEMER_GIT_COMMIT=$commit
echo "building $commit"
cargo test --release --locked -j "${BUILD_JOBS:-4}" -p numerical-relativity-gpu --features emulate --no-run --message-format=json \
  > "$dir/build.json" 2> "$dir/build.log" || { tail -20 "$dir/build.log" >&2; stop "the build failed"; }
python3 - "$dir/build.json" > "$dir/programs" <<'PY' || stop "cannot read the build's messages"
import json, sys
for line in open(sys.argv[1]):
    if line.startswith("{"):
        m = json.loads(line)
        if m.get("reason") == "compiler-artifact" and m["profile"]["test"] and m.get("executable") and "example" not in m["target"]["kind"]:
            print(m["executable"])
PY

# the tests
lib=$(rustc --print sysroot)/lib; export LD_LIBRARY_PATH=$lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
cd gpu || exit 2
ignored=0; : > "$dir/tests"
while read -r x; do
  "$x" --list --ignored 2>/dev/null | sed -n 's/: test$//p' > "$dir/tmp/ignored"
  "$x" --list 2>/dev/null | sed -n 's/: test$//p' | grep -vxFf "$dir/tmp/ignored" | grep -F -- "$filter" | sed "s#^#$x #" >> "$dir/tests"
  ignored=$((ignored + $(grep -cF -- "$filter" "$dir/tmp/ignored")))
done < "$dir/programs"
n=$(wc -l < "$dir/tests"); [ "$n" -gt 0 ] || stop "no test${filter:+ with \"$filter\" in its name}"
echo "$n tests, $jobs at once"
export dir asan PATH="$dir/bin:$PATH" TMPDIR=$dir/tmp
one() {
  local name; name=$(basename "$1" | sed 's/-[0-9a-f]*$//')_${2//::/.}; local log=$dir/logs/$name.log t0=$SECONDS r
  ASAN_OPTIONS=detect_leaks=0:quarantine_size_mb=256:detect_odr_violation=0:log_path=$dir/reports/$name LD_PRELOAD=$asan \
    timeout "$LIMIT" nice -n 19 "$1" --exact --nocapture --test-threads=1 "$2" > "$log" 2>&1; r=$?
  # a process that ran no test ends with 0 as well
  if [ $r = 0 ] && grep -q "^test result: ok. 1 passed" "$log"; then r=passed; else r="failed ($r)"; fi
  printf '%s\t%s\t%s s\n' "$r" "$name" $((SECONDS - t0)) >> "$dir/results.tsv"
}
export -f one
SECONDS=0
xargs -P "$jobs" -L1 bash -c 'one "$0" "$1"' < "$dir/tests"
took=$SECONDS

# was the checker in the kernels? every compiled kernel library must call it
libs=0; bare=0; loads=0
for x in "$dir"/tmp/nr_emulate/k*.so; do
  [ -f "$x" ] || continue
  s=$(nm -D "$x"); libs=$((libs + 1))
  grep -q __asan_init <<< "$s" || { bare=$((bare + 1)); echo "without the checker: $x" >&2; }
  grep -q __asan_report_load8 <<< "$s" && loads=$((loads + 1))
done
passed=$(grep -c "^passed" "$dir/results.tsv"); failed=$((n - passed)); found=$(ls "$dir/reports" | wc -l)
[ "$libs" -gt 0 ] && [ "$bare" = 0 ] && [ "$loads" -gt 0 ] || stop "the checker was not in the kernels ($libs libraries, $bare without it, $loads that check 8-byte reads)"
if [ "$failed" = 0 ] && [ "$found" = 0 ]; then verdict=ok code=0; else verdict=FAILED code=1; fi
{
  echo "running $n tests"
  echo "test result: $verdict. $passed passed; $failed failed; $ignored ignored; 0 measured; 0 filtered out; finished in $took.00s"
} > "$dir/summary.log"
grep -v "^passed" "$dir/results.tsv"; ls "$dir/reports" | sed 's/^/report: /'
cpu=$(sed -n 's/^model name[^:]*: *//p' /proc/cpuinfo | head -1)
echo "Emulated GPU tests with the address checker${filter:+, only \"$filter\"}: $passed passed, $failed failed, $found reports, $libs kernel libraries checked; commit ${commit:0:8}, $(date +%F), ${cpu:-processor unknown}, $jobs at once, $took s" | tee -a "$dir/summary.log"
exit $code
