A=<SCRATCH>/areas/tools; W=$A/../../work/roemer; rm -rf $A/rr; mkdir -p $A/rr/benchmarks/{tools,regression/logs,release_records}; cd $A/rr
cp $W/benchmarks/tools/*release_record.py benchmarks/tools/; cp $W/benchmarks/regression/reference.toml benchmarks/regression/; cp $W/benchmarks/regression/logs/release_0.1[24].0.log benchmarks/regression/logs/
echo "== its own tests"; python3 -B -m pytest -q -p no:cacheprovider benchmarks/tools/test_release_record.py 2>&1 | tail -2
echo "== a log of one of five cases, as NR_REGRESSION_CASES=star writes it"
python3 -I - <<'P'
import re,json
t=open('benchmarks/regression/logs/release_0.14.0.log').read().splitlines()
out=[]
for l in t:
    if l.startswith('# cases:'): l='# cases: star; record: 0'
    if re.match(r'(r1|headon|sgb|sigw)\.',l) or re.match(r'== (r1|headon|sgb|sigw)',l): continue
    out.append(l)
open('star.log','w').write('\n'.join(out)+'\n')
r=json.load(open('<REPO>/benchmarks/release_records/0.14.0.json')); r['version']='0.16.0'; r['released']=None
json.dump(r,open('benchmarks/release_records/0.16.0.json','w'))
P
R="python3 -B benchmarks/tools/release_record.py"
grep -n "^#" star.log; $R add 0.16.0 --name "Release integration test" --command "benchmarks/regression/run.sh" --log star.log | tail -1; $R released 0.16.0 2026-12-31 >/dev/null; $R check 0.16.0; echo "exit $?"
echo "== the suites' commits in that record"; python3 -I -c "
import json; [print('  ',s['name'],s['commit'][:10]) for s in json.load(open('benchmarks/release_records/0.16.0.json'))['suites']]"
echo "== one test of the processor suite, filtered"; printf 'running 1 test\ntest a ... ok\n\ntest result: ok. 1 passed; 0 failed; 0 ignored; 0 measured; 809 filtered out; finished in 0.10s\n' > one.log
$R add 0.16.0 --name "Processor suite" --command "cargo test --workspace --release" --processor x --threads 4 --commit 1234567 --log one.log | tail -1; $R check 0.16.0; echo "exit $?"
echo "== gpu/amd/test_day.sh with uncommitted changes"; rm -rf $A/td; mkdir -p $A/td/gpu/amd $A/td/bin $A/td/home; cd $A/td; cp $W/gpu/amd/test_day.sh gpu/amd/; export HOME=$A/td/home GIT_CONFIG_GLOBAL=$A/cl/gitconfig
cat > bin/cargo <<'C'
#!/bin/bash
[ "$1" = --version ] && { echo "cargo (stand-in)"; exit 0; }
mkdir -p target; cp fake_test.sh target/fake-0a1b2c3d; chmod +x target/fake-0a1b2c3d; echo "  Executable unittests src/lib.rs (target/fake-0a1b2c3d)"
C
cat > fake_test.sh <<'C'
#!/bin/bash
[ "$1" = --list ] && { echo "kernel_matches_processor: test"; exit 0; }
if grep -q good ../kernel.txt; then echo "test result: ok. 1 passed; 0 failed"; else echo "test result: FAILED. 0 passed; 1 failed"; exit 101; fi
C
chmod +x bin/cargo; export PATH=$A/td/bin:$PATH; printf 'bin\nhome\ntarget\n' > .gitignore; echo "good" > kernel.txt; git init -q; git add .; git commit -qm x
echo "good, changed once" > kernel.txt; NR_AMD_TRIAL=1 bash gpu/amd/test_day.sh 2>&1 | tail -4 | cut -c1-160; echo "broken" > kernel.txt; echo "-- the kernel is broken now; the same command:"; NR_AMD_TRIAL=1 bash gpu/amd/test_day.sh > second.log 2>&1; echo "exit $?"; tail -4 second.log | cut -c1-160; ls home/roemer-amd
