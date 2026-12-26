"""What the eleven stress-energy fields cost in the stage kernel of a star run: they ride behind the 22 evolved fields, so the kernel also
dissipates and sums them, although fc_stress_points writes them anew before every stage. star33 = as it is; star22 = the same kernel, the loops
over evolved fields only. Compiled with NVIDIA's compiler, run point by point, counted (MEM-1)."""
import re, subprocess, sys, os, ctypes
S = '<SCRATCH>'; os.chdir(S + '/areas/lead/nv'); sys.path.insert(0, S + '/areas/analysis/py')
base = open('v_hand_sm_89.cu').read()
i = base.rindex('__device__ void matter_stress_energy')
src = '''
__device__ void matter_stress_energy(const MatterPoint* p, Matter* out) {
    out->rho = 0.0 + p->f[0];
    for (int i = 0; i < 3; i++) out->s_i[i] = 0.0 + p->f[1 + i];
    for (int c = 0; c < 6; c++) out->s_ij[c] = 0.0 + p->f[4 + c];
    out->s = 0.0 + p->f[10];
}
__device__ void matter_rhs(const MatterPoint* p, const MatterDerivs* d, double* out) { for (int f = 0; f < 11; f++) out[f] = 0.0; }
__device__ void matter_radiative(int f, double* asym, double* speed) { *asym = 0.0; *speed = 1.0; }
'''
t33 = base[:i] + src
t33 = re.sub(r'#define MATTER_NF \d+', '#define MATTER_NF 11', t33) if '#define MATTER_NF ' in t33 else '#define MATTER_NF 11\n' + t33
t33 = t33.replace('const int band = 3, nf = 22;', 'const int band = 3, nf = 33;')
cut = t33.index('double scale = eps_ko / (64.0 * h) * weight;'); a = t33.index('for (int f = 0; f < nf; f++) {', cut)
t22 = t33[:a] + 'for (int f = 0; f < NZ4C; f++) {' + t33[a + len('for (int f = 0; f < nf; f++) {'):]
t22 = t22.replace('for (int f = 0; f < nf; f++) rk4_update(', 'for (int f = 0; f < 22; f++) rk4_update(').replace('for (int f = 0; f < nf; f++) face[', 'for (int f = 0; f < 22; f++) face[')
for k, t in (('star33', t33), ('star22', t22)):
    n = f'v_{k}_sm_89'; open(n + '.cu', 'w').write(t)
    for c in ([sys.executable, 'nvrtc.py', n + '.cu', 'sm_89', n + '.ptx'], [sys.executable, 'only.py', n + '.ptx', 'lead_stage', n + '.one.ptx']):
        r = subprocess.run(c, capture_output=True, text=True); assert r.returncode == 0, r.stderr[-1500:]
    open(f'k_{k}.c', 'w').write(subprocess.run([sys.executable, 'ptxrun.py', n + '.one.ptx', 'k_' + k], capture_output=True, text=True).stdout)
subprocess.run('gcc -O1 -ffp-contract=off -mfma -w -shared -fPIC -o star.so k_star33.c k_star22.c -lm', shell=True, check=True)
import numpy as np
lib = ctypes.CDLL('./star.so'); n, F = 15, 33; rng = np.random.default_rng(3); np3 = n**3
u = 0.05 * (rng.random((F, np3)) - 0.5); X = np.stack(np.meshgrid(*[np.arange(n) - 7.3] * 3, indexing='ij')).reshape(3, -1) * 0.11
psi = 1 + 0.5 / np.sqrt((X**2).sum(0)); u[0] += psi**-4 - 0.02; u[18] += psi**-2
for c in (0, 3, 5): u[1 + c] += 1
y = rng.random((F, np3)); D, U, L, I = ctypes.c_double, ctypes.c_uint64, ctypes.c_long, ctypes.c_uint32; res = {}
for k in ('star33', 'star22'):
    tot = np.zeros(12); outs = []
    for t in rng.integers(0, (n - 6)**3, 40) if not res else tids:
        if not res: tids = globals().setdefault('T', []); tids.append(t)
        out = np.zeros((F, np3)); acc = np.ones((F, np3)); face = np.zeros((F, 6 * (n - 6)**2)); c = np.zeros(12, dtype=np.int64); p = lambda a: U(a.ctypes.data)
        getattr(lib, 'k_' + k)(p(u), p(y), p(out), p(acc), p(face), I(0), I(n), D(0.11), D(0.3), D(0.02), D(0.1), D(1.7), I(1), D(0.01), D(0.02), L(int(t)), c.ctypes.data_as(ctypes.POINTER(L)))
        tot += c; outs.append(out[:22].copy())
    tids = T; c = tot / len(T); res[k] = outs
    print(f'{k}: add {c[0]:.0f} multiply {c[1]:.0f} fused {c[2]:.0f} divide {c[3]:.0f} compare {c[5]:.0f} loads {c[6]:.0f} stores {c[7]:.0f} | double instructions {c[0] + c[1] + c[2] + 8 * c[3] + 8 * c[4] + c[5]:.0f}')
print('values of the 22 evolved fields that differ:', sum(int((a != b).sum()) for a, b in zip(res['star33'], res['star22'])))
