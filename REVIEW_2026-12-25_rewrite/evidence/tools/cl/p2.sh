. <SCRATCH>/areas/tools/cl/env.sh; cd $TLS; rm -rf home spec repo ../outside; mkdir -p home spec/a spec/b
export GIT_CONFIG_GLOBAL=$TLS/gitconfig GIT_CEILING_DIRECTORIES=$TLS; git config --file $TLS/gitconfig user.name probe; git config --file $TLS/gitconfig user.email probe@example.invalid
one() { printf '[[worker]]\nname = "a"\nkinds = ["cpu"]\ndir = ".tls-a"\nslots = 3\n' > $ROEMER_CLUSTER_DIR/workers.toml; }
job() { printf 'name = "%s"\ncommit = "none"\nrequires = "cpu"\ncommand = "%s"\n%s\n' "$1" "$2" "${3:-}" ; }
echo "##### 7 a missing input; two inputs with one file name"
new seven; one; echo first > spec/a/run.toml; echo second > spec/b/run.toml
job half "true" 'inputs = ["a/run.toml", "late.toml"]' > spec/half.toml; c add spec/half.toml; echo x > spec/late.toml; c add spec/half.toml; c status
job same "cat \$JOB/run.toml" 'inputs = ["a/run.toml", "b/run.toml"]' > spec/same.toml; c add spec/same.toml; echo "inputs kept:"; (cd $J/same/inputs && grep . *)
echo "##### 8 names"
for n in "my job" "x/y" "../../../outside" "n; touch PWNED"; do job "$n" "true" > spec/n.toml; c add spec/n.toml; done; c dispatch; c status | grep -v "^half\|^same"; ls -d ../outside; find home -name 'PWNED*'
echo "##### 9 build and env with a dollar sign"
new nine; printf '[[worker]]\nname = "a"\nkinds = ["cpu"]\ndir = ".tls-a"\nslots = 3\nenv = ["GREETING=\\"cost $5\\""]\n' > $ROEMER_CLUSTER_DIR/workers.toml
mkdir repo; (cd repo; git init -q; echo committed > text.txt; git add .; git commit -qm one; echo "changed, not committed" > text.txt
printf 'name = "dollar"\ncommit = "HEAD"\nrequires = "cpu"\nbuild = "n=5; echo n is $n > built.txt; for f in *.txt; do echo found $f; done; echo job folder $JOB"\ncommand = "cat built.txt text.txt; echo greeting $GREETING; echo label: ${ROEMER_GIT_COMMIT:-none}"\n' > ../spec/dollar.toml
c add ../spec/dollar.toml; c run 1); echo "-- run.sh on the worker"; cat home/.tls-a/jobs/dollar/run.sh; echo "-- build.log"; cat $J/dollar/result/build.log; echo "-- run.log"; cat $J/dollar/result/run.log
echo "##### 10 check a finished duplicate again"
new ten; printf '[[worker]]\nname = "a"\nkinds = ["cpu"]\ndir = ".tls-a"\n[[worker]]\nname = "b"\nkinds = ["cpu"]\ndir = ".tls-b"\n' > $ROEMER_CLUSTER_DIR/workers.toml
printf 'format = 3\n[grid]\nspacing = 0.5\npoints = 13\n[initial_data]\nkind = "flat"\n[evolution]\nt_end = 0.3\n' > spec/flat.toml
job n "$R run --out \$JOB/out \$JOB/flat.toml" 'inputs = ["flat.toml"]
verify = true' > spec/ten.toml; c add spec/ten.toml; T=60 c run 1; tail -2 $J/n.verify/result/run.log | cut -c1-200; m=$(stat -c %y home/.tls-b/jobs/n.verify/out/results/flat.h5)
c retry n.verify; T=60 c run 1; echo "-- log of the second check:"; tail -2 $J/n.verify/result/run.log | cut -c1-250; [ "$m" = "$(stat -c %y home/.tls-b/jobs/n.verify/out/results/flat.h5)" ] && echo "the duplicate's output file was not written again"
echo "##### 11 the same name again with a program of another commit"
sed 's/da0f3d72b4c7/bbbbbbbbbbbb/g' $R > ../bin/roemer-b; chmod +x ../bin/roemer-b; ../bin/roemer-b --version; rm -r $J/n $J/n.verify
job n "$TLS/../bin/roemer-b run --out \$JOB/out \$JOB/flat.toml" 'inputs = ["flat.toml"]' > spec/ten.toml; c add spec/ten.toml; c run 1; cat $J/n/result/run.log | cut -c1-300; grep -c da0f3d72b4c7 $J/n/result/out/results/flat.h5
