"""One interior point of the stage kernel, five programs: the same values? how many operations executed?"""
import ctypes, os, sys
sys.path.insert(0, '<SCRATCH>/areas/analysis/py')
import numpy as np
lib = ctypes.CDLL(os.path.dirname(os.path.abspath(__file__)) + '/kernels.so')
n, F = 15, 22; rng = np.random.default_rng(3); np3 = n**3
u = 0.05 * (rng.random((F, np3)) - 0.5)
X = np.stack(np.meshgrid(*[np.arange(n) - 7.3] * 3, indexing='ij')).reshape(3, -1) * 0.11
psi = 1 + 0.5 / np.sqrt((X**2).sum(0))
# the order of the fields: chi, gt(6), Khat, At(6), Theta, Gam(3), alpha, beta(3)
u[0] += psi**-4 - 0.02; u[18] += psi**-2
for c in (0, 3, 5): u[1 + c] += 1
y = rng.random((F, np3)); K = 'dadd dmul dfma ddiv dsqrt dcmp gload gstore lload lstore int branch'.split()
res = {}
D, U, L, I = ctypes.c_double, ctypes.c_uint64, ctypes.c_long, ctypes.c_uint32
def run(k, tid, stage):
    out = np.zeros((F, np3)); acc = np.ones((F, np3)); face = np.zeros((F, 6 * (n - 6)**2)); c = np.zeros(12, dtype=np.int64)
    p = lambda a: U(a.ctypes.data)
    getattr(lib, 'k_' + k)(p(u), p(y), p(out), p(acc), p(face), I(0), I(n), D(0.11), D(0.3), D(0.02), D(0.1), D(1.7), I(stage), D(0.01), D(0.02), L(tid), c.ctypes.data_as(ctypes.POINTER(L)))
    return out, c
m = n - 6; tids = rng.integers(0, m**3, 60)
print(f"{'program':8}", ' '.join(f'{k:>7}' for k in K), '| double instructions of the card (a division 8, a comparison 1) | outputs unlike the hand-written text')
ref = {t: run('hand', t, 1)[0] for t in tids}
for k in 'hand handmul step0 step1 step2 step3'.split():
    cs, bad, rel = [], 0, 0
    for t in tids:
        o, c = run(k, t, 1); cs.append(c); r = ref[t]; bad += int((o != r).sum()); w = r != 0; rel = max(rel, np.abs(o[w] / r[w] - 1).max())
    c = np.mean(cs, axis=0); dp = c[0] + c[1] + c[2] + 8 * c[3] + 8 * c[4] + c[5]
    print(f'{k:8}', ' '.join(f'{x:7.0f}' for x in c), f'| {dp:7.0f} | {bad} of {len(tids) * F}, largest relative {rel:.1e}')
