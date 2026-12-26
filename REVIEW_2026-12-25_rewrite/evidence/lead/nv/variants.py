"""The stage kernel of a vacuum run: the project's text with the run's options fixed, and the recorded text in four steps
(areas/lead/fewer_ops). Compiled with NVIDIA's compiler as the project does; machine instructions counted per variant."""
import re, subprocess, sys, os
from concurrent.futures import ThreadPoolExecutor
S = '<SCRATCH>'; here = S + '/areas/lead/nv'; os.chdir(here)
full = open('z4c_full.cu').read()
cut = full.index('#ifndef Z4C_BLOCKS  // kernels of a whole grid'); shared = full[:cut]
fe = re.search(r'(//[^\n]*\n)*__device__ __forceinline__ long face_entry\(.*?\n}\n', full, re.S).group(0)
if 'long face_entry(' not in shared: shared += fe
rk = re.search(r'__device__ __forceinline__ void rk4_update\(.*?\n}\n', full, re.S).group(0)
if 'void rk4_update(' not in shared: shared += '\n'.join(l for l in full.splitlines() if re.match(r'#define RK_', l) and l not in shared) + '\n' + rk
alg = full[full.rindex('__device__ void matter_stress_energy'):]
shared = re.sub(r'extern "C" __global__ void (\w+)', r'static __device__ void unused_\1', shared) if False else shared
wrap = open('wrap.txt').read()
hand = 'z4c_rhs_point(x, ix, iy, iz, n, 0, n, nf, h, eps_ko, 0.0, kappa1, kappa2, eta, 1, 0, 1, rv);'
texts = {'hand': (shared, hand)}
for k in range(4):
    texts[f'step{k}'] = (shared + open(f'{S}/areas/lead/fewer_ops/tmp/card_{k}.txt').read(), 'recorded_point(x, p, n, h, eps_ko, kappa1, kappa2, eta, rv);')
archs = sys.argv[1:] or ['sm_89']
def one(a):
    k, arch = a; sh, pt = texts[k]; name = f'v_{k}_{arch}'
    open(name + '.cu', 'w').write(sh + wrap.replace('POINT', pt) + alg)
    r = subprocess.run([sys.executable, 'nvrtc.py', name + '.cu', arch, name + '.ptx'], capture_output=True, text=True)
    if r.returncode: return name, r.stderr[-1500:]
    r = subprocess.run([sys.executable, 'only.py', name + '.ptx', 'lead_stage', name + '.one.ptx'], capture_output=True, text=True)
    if r.returncode: return name, r.stderr[-500:]
    r = subprocess.run(['py/nvidia/cuda_nvcc/bin/ptxas', '-v', '-arch=' + arch, '-o', name + '.cubin', name + '.one.ptx'], capture_output=True, text=True)
    info = ' '.join(l.replace('ptxas info    :', '').strip() for l in (r.stdout + r.stderr).splitlines() if 'spill' in l or 'registers' in l or 'rror' in l)
    c = subprocess.run([sys.executable, 'count.py', name + '.cubin'], capture_output=True, text=True).stdout
    return name, c + '   ' + info
with ThreadPoolExecutor(2) as ex:
    for name, r in ex.map(one, [(k, a) for a in archs for k in texts]): print(r if r.startswith(name) else name + ': ' + r, flush=True)
