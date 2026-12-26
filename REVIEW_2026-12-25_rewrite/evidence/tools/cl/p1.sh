. <SCRATCH>/areas/tools/cl/env.sh; cd $TLS; rm -rf d home host-* spec; mkdir -p home spec d/a d/b
echo "##### 1 compare: missing folders, different results"
new one; c compare $TLS/no-such-1 $TLS/no-such-2
printf 't,v\n0,1\n1,2\n' > d/a/x.csv; printf 't,v\n0,1\n1,3\n' > d/b/x.csv; c compare d/a d/b
echo "##### 2 a job that was killed; a worker that was renamed"
printf '[[worker]]\nname = "a"\nkinds = ["cpu"]\ndir = ".tls-a"\nslots = 3\n' > $ROEMER_CLUSTER_DIR/workers.toml
printf 'name = "tlskill"\ncommit = "none"\nrequires = "cpu"\ncommand = "sleep 97"\n' > spec/k.toml
c add spec/k.toml; c dispatch; sleep 0.5; p=$(pgrep -f 'bash .tls-a/jobs/tlskill/run.sh' | head -1); g=$(ps -o pgid= -p $p | tr -d ' '); echo "killing my own process group $g"; kill -9 -- -$g; sleep 0.3
c collect; c status; T=5 c run 1; sed -i 's/name = "a"/name = "a2"/' $ROEMER_CLUSTER_DIR/workers.toml; c collect; T=4 c run 1
echo "##### 3 a state file cut short; exit status when a job failed"
new three; printf '[[worker]]\nname = "a"\nkinds = ["cpu"]\ndir = ".tls-a"\nslots = 3\n' > $ROEMER_CLUSTER_DIR/workers.toml
printf 'name = "bad"\ncommit = "none"\nrequires = "cpu"\ncommand = "exit 3"\n' > spec/bad.toml
printf 'name = "cut"\ncommit = "none"\nrequires = "cpu"\ncommand = "true"\n' > spec/cut.toml
c add spec/bad.toml; c add spec/cut.toml; : > $J/cut/state.toml; c run 1; c status
echo "##### 4 one failed fetch"
new four; printf '[[worker]]\nname = "s"\nssh = "hostx"\nkinds = ["cpu"]\ndir = ".tls-s"\nslots = 1\n' > $ROEMER_CLUSTER_DIR/workers.toml
for n in f1 f2 f3; do printf 'name = "%s"\ncommit = "none"\nrequires = "cpu"\ncommand = "echo result > $JOB/out/r.txt"\n' $n > spec/$n.toml; c add spec/$n.toml | head -2; done
FAIL_TAR=f1 c run 1; c status
echo "##### 5 the connection is lost after the start"
new five; printf '[[worker]]\nname = "s"\nssh = "hostx"\nkinds = ["cpu"]\ndir = ".tls-s"\nslots = 1\n' > $ROEMER_CLUSTER_DIR/workers.toml
printf 'name = "twice"\ncommit = "none"\nrequires = "cpu"\ncommand = "echo started by $$ >> $JOB/out/starts.txt; sleep 4; echo ended >> $JOB/out/starts.txt"\n' > spec/tw.toml
c add spec/tw.toml; LOSE_AFTER=twice c dispatch; c status; c dispatch; sleep 0.5; echo "processes of this job now: $(pgrep -fc 'bash .tls-s/jobs/twice/run.sh')"; c run 1; cat $J/twice/result/out/starts.txt
echo "##### 6 cancel while another process dispatches"
new six; printf '[[worker]]\nname = "s"\nssh = "hostx"\nkinds = ["cpu"]\ndir = ".tls-s"\nslots = 3\n' > $ROEMER_CLUSTER_DIR/workers.toml
for n in c1 c2; do printf 'name = "%s"\ncommit = "none"\nrequires = "cpu"\ncommand = "sleep 3"\n' $n > spec/$n.toml; c add spec/$n.toml | head -2; done
( SLOW=1 c dispatch > six.log ) & sleep 1; c cancel c2; wait; cat six.log; c status; sleep 3; c collect | head -5
