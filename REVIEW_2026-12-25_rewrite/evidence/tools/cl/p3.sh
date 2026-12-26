export RUSTUP_HOME=${RUSTUP_HOME:-<RUSTUP>}
. <SCRATCH>/areas/tools/cl/env.sh; cd $TLS; W=$TLS/../../../work/roemer; PYT=$TLS/../../analysis/py
export CARGO_HOME=$TLS/cargohome CARGO_BUILD_JOBS=2 CARGO_NET_OFFLINE=true GIT_CONFIG_GLOBAL=$TLS/gitconfig GIT_CEILING_DIRECTORIES=$TLS
rm -rf home spec repo2; mkdir -p home spec cargohome
echo "##### 10 check a finished duplicate again"
new ten; printf '[[worker]]\nname = "a"\nkinds = ["cpu"]\ndir = ".tls-a"\n[[worker]]\nname = "b"\nkinds = ["cpu"]\ndir = ".tls-b"\n' > $ROEMER_CLUSTER_DIR/workers.toml
printf 'format = 3\n[grid]\nspacing = 0.5\npoints = 13\n[initial_data]\nkind = "flat"\n[evolution]\nt_end = 0.25\n[[observe]]\nkind = "constraints"\nevery = 0.125\n' > spec/flat.toml
job() { printf 'name = "%s"\ncommit = "%s"\nrequires = "cpu"\nbuild = "%s"\ncommand = "%s"\n%s\n' "$@"; }
job n none "" "$R run --out \$JOB/out \$JOB/flat.toml" 'inputs = ["flat.toml"]
verify = true' > spec/ten.toml; c add spec/ten.toml; T=60 c run 1; F=home/.tls-b/jobs/n.verify/out/flat.h5
echo "-- one number of the duplicate's file on worker b is changed (a fault of that machine); then the documented 'checks again':"
PYTHONPATH=$PYT python3 -B -c "
import h5py; f=h5py.File('$F','r+'); g=f['constraints']; k=[x for x in g if x!='t'][0]; print('column',k,g[k][-1],'-> +1e-3'); g[k][-1]+=1e-3"
c retry n.verify; T=60 c run 1; tail -1 $J/n.verify/result/run.log | cut -c1-260 | sed "s#$TLS/##g"; cat $J/n/verify.txt | cut -c1-200
echo "##### 11 the same job name again with a program of another commit"
rm -r $J/n $J/n.verify; job n none "" "$TLS/../bin/roemer-b run --out \$JOB/out \$JOB/flat.toml" 'inputs = ["flat.toml"]' > spec/ten.toml; $TLS/../bin/roemer-b --version; c add spec/ten.toml; c run 1; tail -1 $J/n/result/run.log | cut -c1-260 | sed "s#$TLS/##g"
PYTHONPATH=$PYT python3 -B -c "
import h5py; print('commit in the collected output:', h5py.File('$J/n/result/out/flat.h5').attrs['git_commit'])"
echo "##### 12 the guide's own example job, with a small crate named roemer that has the project's build.rs"
mkdir -p repo2/roemer/src; cd repo2; git init -q; printf '[workspace]\nmembers = ["roemer"]\nresolver = "2"\n' > Cargo.toml; printf '[package]\nname = "roemer"\nversion = "0.0.1"\nedition = "2021"\n' > roemer/Cargo.toml; cp $W/roemer/build.rs roemer/build.rs
m() { printf 'fn main() { println!("program %s, label {}", env!("NR_GIT_COMMIT")); }\n' "$1" > roemer/src/main.rs; }
m one; printf 'target\n' > .gitignore; cargo generate-lockfile --offline 2>/dev/null; git add .; git commit -qm one; one=$(git rev-parse HEAD)
new twelve; printf '[[worker]]\nname = "a"\nkinds = ["cpu"]\ndir = ".tls-c"\nslots = 2\n' > $ROEMER_CLUSTER_DIR/workers.toml
job guide HEAD "cargo build --release -p roemer" "./target/release/roemer run" "" > ../spec/g.toml; c add ../spec/g.toml; T=60 c run 1; cat $J/guide/result/run.log
echo "##### 13 two commits on one worker with two slots"
job slow $one "cargo build --release -p roemer" "sleep 6; \$CARGO_TARGET_DIR/release/roemer" "" > ../spec/s.toml; c add ../spec/s.toml; m two; git commit -qam two; job fast HEAD "cargo build --release -p roemer" "\$CARGO_TARGET_DIR/release/roemer" "" > ../spec/f.toml; c add ../spec/f.toml
T=60 c run 1; echo "slow (commit ${one:0:12}) ran: $(cat $J/slow/result/run.log)"; echo "fast (commit $(git rev-parse --short=12 HEAD)) ran: $(cat $J/fast/result/run.log)"
echo "##### 14 the worker's home is itself a git repository (dotfiles)"
( cd $HOME; git init -q; echo x > dot; git add dot; git commit -qm dot; echo "commit of the home folder: $(git rev-parse --short=12 HEAD)" ); (unset GIT_CEILING_DIRECTORIES; job third HEAD "touch roemer/src/main.rs; cargo build --release -p roemer" "\$CARGO_TARGET_DIR/release/roemer" "" > ../spec/t.toml; c add ../spec/t.toml; T=60 c run 1); cat $J/third/result/run.log
echo "##### 15 a source changed without git add"
git status --short; cargo build -q --offline; ./target/debug/roemer; m three; cargo build -q --offline; ./target/debug/roemer; git status --short; cargo build -q --offline; ./target/debug/roemer
