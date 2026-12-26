#!/usr/bin/env python3
"""Planted-fault campaign. Phase 1 (cover): every test alone, one thread, which sites it reaches, its processor time.
Phase 2 (faults): for every fault the tests that reach it, quickest first, until one fails (or the budget is used up).
usage: campaign.py cover|faults|report JOBS"""
import glob, json, os, re, signal, subprocess, sys, threading, time
from concurrent.futures import ThreadPoolExecutor
Q = os.path.dirname(os.path.abspath(__file__)); S = os.path.dirname(os.path.dirname(Q))
BUILD = f'{S}/target_mut/release/build/numerical-relativity'
CWD = f'{Q}/ws/solver'
OUT = f'{Q}/out'; os.makedirs(OUT, exist_ok=True)
LIMIT = 400.0        # processor seconds for one test in phase 1
BUDGET = 150.0       # processor seconds for one fault in phase 2
lock = threading.Lock()

def programs():
    out = {}
    for line in open(f'{Q}/build.log'):
        m = re.match(r'\s*Executable .*?\((.+)\)', line)
        if m:
            p = m.group(1); p = p if p.startswith('/') else f'{Q}/ws/{p}'
            name = re.sub(r'-[0-9a-f]{16}$', '', os.path.basename(p)); out[name] = p
    return out

def run(prog, test, mutant, wall, cover=None):
    env = dict(os.environ, RAYON_NUM_THREADS='1', RUST_BACKTRACE='0', MUTANT=str(mutant), TMPDIR=f'{OUT}/tmp')
    if cover: env['MUTANT_COVER'] = cover
    t = time.time()
    p = subprocess.Popen(['nice', '-n', '19', prog, '--exact', test, '--test-threads', '1'], cwd=CWD, env=env, stdin=subprocess.DEVNULL,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT, start_new_session=True)
    late = []
    def kill():
        late.append(1)
        try: os.killpg(p.pid, signal.SIGKILL)
        except ProcessLookupError: pass
    timer = threading.Timer(wall, kill); timer.start()
    text = p.stdout.read(); _, status, use = os.wait4(p.pid, 0); p.returncode = os.waitstatus_to_exitcode(status); timer.cancel()
    return dict(code=p.returncode, late=bool(late), cpu=use.ru_utime + use.ru_stime, wall=time.time() - t, tail=text[-400:].decode('utf8', 'replace'))

def cover(jobs):
    os.makedirs(f'{OUT}/cover', exist_ok=True); os.makedirs(f'{OUT}/tmp', exist_ok=True)
    done = {}
    path = f'{OUT}/cover.jsonl'
    if os.path.exists(path):
        for l in open(path): r = json.loads(l); done[(r['prog'], r['test'])] = r
    work = []
    for name, prog in programs().items():
        every = [l[:-6] for l in subprocess.run([prog, '--list', '--format', 'terse'], cwd=CWD, capture_output=True, text=True).stdout.splitlines() if l.endswith(': test')]
        ignored = {l[:-6] for l in subprocess.run([prog, '--list', '--format', 'terse', '--ignored'], cwd=CWD, capture_output=True, text=True).stdout.splitlines() if l.endswith(': test')}
        work += [(name, prog, t) for t in every if t not in ignored and (name, t) not in done]
    print(len(work), 'tests to run,', len(done), 'known', flush=True)
    log = open(path, 'a')
    def one(w):
        name, prog, test = w
        c = f"{OUT}/cover/{name}.{re.sub(r'[^A-Za-z0-9_]', '_', test)}"
        r = run(prog, test, 'cover', LIMIT * 8, c)
        r.update(prog=name, test=test, sites=[int(x) for x in open(c).read().split()] if os.path.exists(c) else [])
        with lock: log.write(json.dumps(r) + '\n'); log.flush()
    with ThreadPoolExecutor(jobs) as ex: list(ex.map(one, work))

def faults(jobs):
    progs = programs(); tests = [json.loads(l) for l in open(f'{OUT}/cover.jsonl')]
    good = [t for t in tests if t['code'] == 0]
    path = f'{OUT}/faults.jsonl'; done = set()
    if os.path.exists(path): done = {json.loads(l)['id'] for l in open(path)}
    log = open(path, 'a')
    def one(m):
        reach = sorted((t for t in good if m['id'] in t['sites']), key=lambda t: t['cpu'])
        used, ran, found = 0.0, 0, None
        for t in reach:
            if used + t['cpu'] > BUDGET: break
            r = run(progs[t['prog']], t['test'], m['id'], 20 + 40 * t['cpu']); used += r['cpu']; ran += 1
            if r['code'] != 0: found = dict(prog=t['prog'], test=t['test'], how='time' if r['late'] else 'crash' if r['code'] < 0 else 'fails', tail=r['tail'][-300:]); break
        with lock: log.write(json.dumps(dict(id=m['id'], reached=len(reach), ran=ran, used=used, found=found)) + '\n'); log.flush()
    todo = [m for m in json.load(open(f'{Q}/mutants.json'))['mutants'] if m['id'] not in done]
    print(len(todo), 'faults to try', flush=True)
    with ThreadPoolExecutor(jobs) as ex: list(ex.map(one, todo))

if __name__ == '__main__':
    {'cover': cover, 'faults': faults}[sys.argv[1]](int(sys.argv[2]))
