"""The fill of the edge of a refined box, as it is and in two parts, with the kernels as NVIDIA's compiler makes them (PTX, run on a processor):
the same bits? how many double-precision instructions per value?   count.py REFINE.CU [POINTS OF THE CHILD]
Needs ../nv/nvrtc.py and ../ptx/ptxc.py."""
import ctypes, os, subprocess, sys, tempfile
here = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [here + '/../nv', here + '/../ptx', here + '/../../analysis/py']
sys.dont_write_bytecode = True
import numpy as np, nvrtc, ptxc
src = os.path.dirname(os.path.abspath(sys.argv[1])); nc = int(sys.argv[2]) if len(sys.argv) > 2 else 33
text = '#include <stdint.h>\n' * 0 + open(src + '/band.cu').read() + open(sys.argv[1]).read()
names = ['rf_fill_band', 'rf_edge', 'rf_edge_combine']
c, order, params = ptxc.module(nvrtc.compile(text, 'sm_89'), names)
out = [ptxc.HEAD, 'struct p3 { unsigned x, y, z; }; static __thread struct p3 blockIdx, threadIdx, blockDim, gridDim;\n', c]
for i, k in enumerate(order):
    out.append(f'void run_{k}(void** a, long n, unsigned long* c) {{ blockDim.x = 256; blockDim.y = blockDim.z = 1; memset(p_count[{i}], 0, sizeof p_count[{i}]);\n'
               f' for (long t = 0; t < n; t++) {{ blockIdx.x = t / 256; threadIdx.x = t % 256; ptx_{k}(' + ', '.join(f'*({ptxc.CT[t]}*)a[{j}]' for j, (_, t) in enumerate(params[k])) + f'); }}\n for (int k = 0; k < NK; k++) c[k] = p_count[{i}][k]; }}')
d = tempfile.mkdtemp(dir=here); open(d + '/k.c', 'w').write('\n'.join(out))
subprocess.check_call(['gcc', '-O1', '-ffp-contract=off', '-fno-strict-aliasing', '-shared', '-fPIC', '-w', '-o', d + '/k.so', d + '/k.c', '-lm'])
lib = ctypes.CDLL(d + '/k.so'); [os.remove(d + '/' + f) for f in os.listdir(d)]; os.rmdir(d)
nf, band, np_ = 22, 3, nc; rng = np.random.default_rng(5)
points = nc**3 - (nc - 2 * band)**3; n = points * nf
old, new, older = (rng.standard_normal(nf * np_**3) for _ in range(3))
# the child in the middle of its parent, spacing one half, shifted by a quarter of the parent's spacing: every weight counts
x = (np_ - 1) / 2 + (np.arange(nc) - (nc - 1) / 2) / 2 + 0.25; b = np.clip(np.floor(x).astype(int) - 1, 0, np_ - 4); s = x - b
w = np.stack([np.prod([(s - m) / (k - m) for m in range(4) if m != k], axis=0) for k in range(4)], axis=1)
base = np.tile(b, 3).astype(np.int32); wt = np.tile(w, (3, 1)).ravel()
def run(k, *a):
    v = []
    for q in a: v.append(ctypes.c_uint64(q.ctypes.data) if isinstance(q, np.ndarray) else ctypes.c_double(q) if isinstance(q, float) else ctypes.c_int(q))
    c = np.zeros(12, dtype=np.uint64)
    getattr(lib, 'run_' + k)((ctypes.c_void_p * len(v))(*[ctypes.cast(ctypes.byref(q), ctypes.c_void_p) for q in v]), ctypes.c_long(n), c.ctypes.data_as(ctypes.POINTER(ctypes.c_ulong)))
    return c
def per(c): return (c[0] + c[1] + 8 * c[2] + 8 * c[3] + c[4] + c[5]) / n, c[6] / n
print(f'box of {nc} points per side, {nf} fields, {points} points of the edge, {n} values')
for has in (1, 0):
    E = [np.zeros(n) for _ in range(3)]; ce = [run('rf_edge', E[i], nc, nf, band, st, np_, base, wt) for i, st in enumerate((older, old, new))]
    bad = 0
    for q in (0.0, 0.25, 0.5, 1.0):
        W = ((q * (q - 1) / 2, 1 - q * q, q * (q + 1) / 2) if has else (0.0, 1 - q, q)); W = [float(v) for v in W]
        A, B = np.zeros(nf * nc**3), np.zeros(nf * nc**3)
        ca = run('rf_fill_band', A, nc, nf, band, old, new, older, has, np_, *W, base, wt)
        cb = run('rf_edge_combine', B, nc, nf, band, *E, has, *W)
        bad += int((A.view(np.int64) != B.view(np.int64)).sum()); assert (A != 0).sum() >= n - 10 * nf or q in (0.0, 1.0)
    (fa, la), (fe, le), (fb, lb) = per(ca), per(ce[1]), per(cb)
    states = 2          # old and new are new in every step of the parent; the older one is kept from the step before
    print(f"{'with' if has else 'without'} an older state: values that differ {bad} of {4 * n}; double instructions per value: one filling as it is {fa:.0f}; one state interpolated {fe:.0f}, one combination {fb:.0f};"
          f' per step of the parent (8 fillings) {8 * fa:.0f} -> {states * fe + 8 * fb:.0f}, {8 * fa / (states * fe + 8 * fb):.1f} times fewer; loads {8 * la:.0f} -> {states * le + 8 * lb:.0f}')
