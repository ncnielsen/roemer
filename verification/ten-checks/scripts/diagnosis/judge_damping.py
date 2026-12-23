"""Marks 1g and 1h of ../../plan_repairs.md. usage: judge_damping.py H5DUMP OUT_DIR   (H5DUMP: the solver's example h5dump)"""
import subprocess,sys,os
def rd(name,series):
    f=f'{sys.argv[2]}/{name}.h5'
    if not os.path.exists(f): return None
    return [[float(v) for v in l.split(',')] for l in subprocess.run([sys.argv[1],f,series],capture_output=True,text=True,check=True).stdout.splitlines() if l and l[0]!='#']
for k in('0.1','0.02'):
    for body,end in(('hole',20),('star',200)):
        a,b=(rd(f'{body}_k{k}_{x}','constraints') for x in('plain','divided'))
        if not a or not b: print(body,k,'not run'); continue
        full=a[-1][0]==b[-1][0]==end; fin=all(abs(v)<1e300 for r in a+b for v in r)
        r=[(q[1]/p[1],p[0]) for p,q in zip(a,b) if p[0]>0]
        print(f'{body} kappa1={k}: to t={b[-1][0]:g}, finite {fin}; H_rms at the end {a[-1][1]:.3e} plain, {b[-1][1]:.3e} divided; ratio at the outputs {min(r)[0]:.3f} (t={min(r)[1]:g}) .. {max(r)[0]:.3f} (t={max(r)[1]:g})')
        ok=full and fin
        if body=='hole':
            ok=ok and max(r)[0]<=1.5
            h=[rd(f'{body}_k{k}_{x}','horizon') for x in('plain','divided')]
            for x,q in zip(('plain','divided'),h):
                if q: print('   horizon',x,'first',q[0][:6],'last',q[-1][:6])
        else:
            c=[max(abs(q[1]/s[0][1]-1) for q in s) for s in(rd(f'{body}_k{k}_{x}','fluid') for x in('plain','divided'))]
            print(f'   largest change of the central density {c[0]:.4e} plain, {c[1]:.4e} divided, ratio {c[1]/c[0]:.3f}'); ok=ok and c[1]<=1.5*c[0]
        print('   ->','PASS' if ok else 'FAIL')
