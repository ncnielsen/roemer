"""Runs every test of the emulated card alone, JOBS at a time, and records time and result.  python3 run_all.py JOBS"""
import concurrent.futures as cf, glob, json, os, resource, subprocess, sys, time
S='<SCRATCH>'; HERE=S+'/areas/lead/emulated'; OUT=HERE+'/out.jsonl'
done=set()
if os.path.exists(OUT): done={(json.loads(l)['prog'],json.loads(l)['test']) for l in open(OUT)}
progs=[]
for l in open(S+'/areas/lead/build_gpu_tests.log'):
    if 'Executable' in l: progs.append(l.split('(')[1].split(')')[0])
tests=[]
for p in progs:
    o=subprocess.run([p,'--list'],capture_output=True,text=True,cwd=S+'/work/roemer/gpu').stdout
    ig=subprocess.run([p,'--list','--ignored'],capture_output=True,text=True,cwd=S+'/work/roemer/gpu').stdout
    ig={x[:-6] for x in ig.splitlines() if x.endswith(': test')}
    tests+=[(p,x[:-6]) for x in o.splitlines() if x.endswith(': test') and x[:-6] not in ig]
tests=[t for t in tests if (os.path.basename(t[0]).rsplit('-',1)[0],t[1]) not in done]
print(len(tests),'to run',flush=True)
def one(t):
    p,name=t; t0=time.time(); env=dict(os.environ,RAYON_NUM_THREADS='1',RUST_TEST_THREADS='1')
    try:
        r=subprocess.run(['bash','-c','TIMEFORMAT="CPU %U %S"; time nice -n 15 "$0" --exact "$1"',p,name],capture_output=True,text=True,cwd=S+'/work/roemer/gpu',env=env,timeout=1500)
        code=r.returncode; tail=(r.stdout+r.stderr)[-1500:]
        cpu=sum(float(v) for l in r.stderr.splitlines() if l.startswith('CPU') for v in l.split()[1:3])
    except subprocess.TimeoutExpired: code='timeout'; tail=''; cpu=None
    rec=dict(prog=os.path.basename(p).rsplit('-',1)[0],test=name,code=code,wall=round(time.time()-t0,1),cpu=cpu,tail=tail if code else tail[-300:])
    with open(OUT,'a') as f: f.write(json.dumps(rec)+'\n')
with cf.ThreadPoolExecutor(int(sys.argv[1])) as ex: list(ex.map(one,tests))
print('finished',flush=True)
