#!/usr/bin/env python3
"""In the place of the emulation's compiler: the kernel text goes through NVIDIA's compiler, what comes out runs on the processor.
PTX_CHECK=count writes the counts of every kernel at the end of the process to $PTX_COUNTS. Calls that are not the emulation's go to the real g++."""
import hashlib, os, re, subprocess, sys
sys.dont_write_bytecode = True
here = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); sys.path.insert(0, here); sys.path.insert(0, here + '/../nv')
args = sys.argv[1:]; cpp = [a for a in args if a.endswith('.cpp')]
src = open(cpp[0]).read() if cpp else ''
if 'nr_threads()' not in src: sys.exit(subprocess.call(['/usr/bin/g++', *args]))
import nvrtc, ptxc, split
head, text, tail, names = split.split(src)
arch = os.environ.get('PTX_ARCH', 'sm_89')
store = f'{here}/store/{hashlib.sha256((arch + text).encode()).hexdigest()[:16]}'
os.makedirs(here + '/store', exist_ok=True)
if not os.path.exists(store + '.ptx'):
    ptx = nvrtc.compile(text, arch); open(store + f'.{os.getpid()}', 'w').write(ptx); os.replace(store + f'.{os.getpid()}', store + '.ptx')
c, order, params = ptxc.module(open(store + '.ptx').read(), names)
out = [ptxc.HEAD, 'struct nr_dim3 { unsigned x, y, z; };\nstatic __thread struct nr_dim3 blockIdx, threadIdx, blockDim, gridDim;\n', c]
out.append('static int nr_threads(void) { const char* s = getenv("NR_EMULATE_THREADS"); int n = s ? atoi(s) : 4; return n > 0 ? n : 1; }')
n = len(order)
out.append(f'static uint64_t p_total[{n}][NK], p_launches[{n}], p_threads[{n}];')
for i, k in enumerate(order):
    ps = params[k]; call = ', '.join(f'*({ptxc.CT[t]}*)a[{j}]' for j, (_, t) in enumerate(ps))
    out.append(f'''void nr_launch_{k}(void** a, unsigned gx, unsigned gy, unsigned gz, unsigned bx, unsigned by, unsigned bz) {{
    long blocks = (long)gx * gy * gz;
    __sync_fetch_and_add(&p_launches[{i}], 1); __sync_fetch_and_add(&p_threads[{i}], (uint64_t)blocks * bx * by * bz);
    #pragma omp parallel num_threads(nr_threads())
    {{
        memset(p_count, 0, sizeof p_count);
        #pragma omp for schedule(dynamic, 16)
        for (long b = 0; b < blocks; b++) {{
            gridDim = (struct nr_dim3){{gx, gy, gz}}; blockDim = (struct nr_dim3){{bx, by, bz}};
            blockIdx = (struct nr_dim3){{(unsigned)(b % gx), (unsigned)((b / gx) % gy), (unsigned)(b / ((long)gx * gy))}};
            for (unsigned t = 0; t < bx * by * bz; t++) {{
                threadIdx = (struct nr_dim3){{t % bx, (t / bx) % by, t / (bx * by)}};
                ptx_{k}({call});
            }}
        }}
        for (int k = 0; k < NK; k++) __sync_fetch_and_add(&p_total[{i}][k], p_count[{i}][k]);
    }}
}}''')
out.append('static const char* const p_name[] = {' + ', '.join(f'"{k}"' for k in order) + '};')
out.append(f'''__attribute__((destructor)) static void p_report(void) {{
    const char* f = getenv("PTX_COUNTS"); if (!f) return;
    FILE* o = fopen(f, "a"); if (!o) return;
    for (int i = 0; i < {n}; i++) if (p_launches[i]) {{
        fprintf(o, "%s %lu %lu", p_name[i], p_launches[i], p_threads[i]);
        for (int k = 0; k < NK; k++) fprintf(o, " %lu", p_total[i][k]);
        fprintf(o, "\\n");
    }}
    fclose(o);
}}''')
so = args[args.index('-o') + 1]; cfile = store + f'.{os.getpid()}.c'; open(cfile, 'w').write('\n'.join(out))
r = subprocess.call(['/usr/bin/gcc', os.environ.get('PTX_OPT', '-O1'), '-ffp-contract=off', '-fno-strict-aliasing', '-fopenmp', '-shared', '-fPIC', '-w', '-o', so, cfile, '-lm'])
os.remove(cfile) if not os.environ.get('PTX_KEEP') else os.replace(cfile, store + '.c')
sys.exit(r)
