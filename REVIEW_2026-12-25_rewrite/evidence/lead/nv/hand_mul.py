"""RW-25 tried on the hand-written kernel: divisions by numbers that are the same at every point become multiplications, by five text rules.
The compiler computes 1/(12 h) and the like once. Writes v_handmul_ARCH.*, k_handmul.c and prints the counts; the patch for a copy of
gpu/src/z4c.cu is z4c_rw25.patch. The Rust text (z4c.rs, z4c_grid.rs) needs the same rules, else card and processor differ in the last bits."""
import re, subprocess, sys, os, difflib
S = '<SCRATCH>'; os.chdir(S + '/areas/lead/nv')
RULES = [(r'/ \(12\.0 \* h\)', '* (1.0 / (12.0 * h))'), (r'/ \(12\.0 \* h2\)', '* (1.0 / (12.0 * h2))'), (r'/ \(144\.0 \* h2\)', '* (1.0 / (144.0 * h2))'),
         (r'(?<![\d.]) / 3\.0\b', ' * (1.0 / 3.0)')]
def cheaper(t):
    n = 0
    for a, b in RULES:
        t, k = re.subn(a, b, t); n += k
    return t, n
if __name__ == '__main__':
    arch = sys.argv[1] if len(sys.argv) > 1 else 'sm_89'
    src = open(S + '/work/roemer/gpu/src/z4c.cu').read(); new, n = cheaper(src); print(n, 'places changed in z4c.cu')
    open('z4c_rw25.patch', 'w').writelines(difflib.unified_diff(src.splitlines(1), new.splitlines(1), 'a/gpu/src/z4c.cu', 'b/gpu/src/z4c.cu', n=1))
    t, _ = cheaper(open(f'v_hand_{arch}.cu').read()); name = f'v_handmul_{arch}'
    open(name + '.cu', 'w').write(t)
    for c in ([sys.executable, 'nvrtc.py', name + '.cu', arch, name + '.ptx'], [sys.executable, 'only.py', name + '.ptx', 'lead_stage', name + '.one.ptx']):
        r = subprocess.run(c, capture_output=True, text=True); assert r.returncode == 0, r.stderr[-1500:]
    r = subprocess.run(['py/nvidia/cuda_nvcc/bin/ptxas', '-v', '-arch=' + arch, '-o', name + '.cubin', name + '.one.ptx'], capture_output=True, text=True)
    print(' '.join(l.replace('ptxas info    :', '').strip() for l in (r.stdout + r.stderr).splitlines() if 'spill' in l or 'registers' in l or 'rror' in l))
    print(subprocess.run([sys.executable, 'count.py', name + '.cubin'], capture_output=True, text=True).stdout)
    open('k_handmul.c', 'w').write(subprocess.run([sys.executable, 'ptxrun.py', name + '.one.ptx', 'k_handmul'], capture_output=True, text=True).stdout)
