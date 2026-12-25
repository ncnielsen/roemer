"""Marks 3a to 3i of ../../plan_repairs.md, against the numbers of D18 in ../../plan_marks.md (rows 4, 7, 8). usage: judge_part3.py OUT_DIR"""
import sys,math,os
out=sys.argv[1]
def run(name):
    f=f'{out}/{name}.csv'
    if not os.path.exists(f): return None
    r=[];crash=None
    for l in open(f):
        if l[0]=='#': crash=l.strip()
        elif l[0] not in 'TP': q=l.split(','); r.append((float(q[0]),float(q[1]),float(q[2])))
    return r,crash
def order(a,b): return math.log2(a/b)
def ok(b): return 'PASS' if b else 'FAIL'
def table(title,cs):
    print(title); r={}
    for rho,c in cs.items():
        if c is None: print(f'   rho={rho}: not run'); continue
        s,crash=c; late=max((v for t,v,_ in s if t>900),default=float('nan')); whole=max(v for _,v,_ in s)
        r[rho]=(whole,late); print(f'   rho={rho}: whole {whole:.3e} late {late:.3e}  ratio to D18 {whole/D[rho][0]:.2f} / {late/D[rho][1]:.2f}  {crash or "to T=%g"%s[-1][0]}')
    if 2 in r and 4 in r: print('   order whole %.2f late %.2f'%(order(r[2][0],r[4][0]),order(r[2][1],r[4][1])))
    return r
D={1:(.111,3.15e-3),2:(6.23e-3,1.96e-4),4:(3.64e-4,1.25e-5)}
g=lambda c,extra='':{r:run(f'gowdy-collapsing_{r}_{c}_0.05_1_0.25_1000_specified{extra}') for r in(1,2,4)}
r=table('3a our Z4c, collapsing (ratio: not a verdict, another system)',g('z4c'))
if 4 in r: print('   3a ->',ok(all(3.5<=order(r[2][i],r[4][i])<=4.5 for i in(0,1))))
r=table('3b, 3c D18 system, Theta damped at 2 kappa alpha',g('d18'))
if 4 in r: print('   3b ->',ok(all(r[q][i]<=2*D[q][i] for q in r for i in(0,1))),' 3c ->',ok(all(3.5<=order(r[2][i],r[4][i])<=4.5 for i in(0,1))))
table('3d D18 system, Theta damped at kappa alpha as printed (reported)',g('d18','_ktheta=1'))
print('3e D18 system, gauge wave 0.1')
G={(2,50):1.54e-2,(4,50):1.02e-3,(4,100):9.82e-3,(1,50):.241,(1,100):.393,(2,100):.142}; ends={1:145,2:190,4:300}
for rho in(1,2,4):
    c=run(f'gauge-wave-0.1_{rho}_d18_1_1_0.25_400_specified_every=1')
    if c is None: print(f'   rho={rho}: not run'); continue
    s,crash=c; end=next((t for t,v,_ in s if v>1),s[-1][0])
    for T in(50,100):
        v=next((v for t,v,_ in s if t==T),float('nan')); print(f'   rho={rho} T={T}: {v:.3e}, D18 {G[rho,T]:.3e}, ratio {v/G[rho,T]:.2f}',ok(v<=2*G[rho,T]) if (rho,T) in((2,50),(4,50),(4,100)) else '(no mark)')
    print(f'   rho={rho}: error above 1 or last output at T={end:g}, asked {ends[rho]} ->',ok(end>=ends[rho]),crash or '')
print('3g, 3h, 3i expanding Gowdy with kappa/alpha (t = T + 1)')
E={'ccz4':{(2,5):6.32e-3,(4,5):3.88e-4,(2,10):2.96,(4,10):.231},'d18':{(2,5):9.22e-3,(4,5):5.67e-4,(2,10):8.95,(4,10):.628}}
EE={'z4c':{1:18,2:23,4:24},'ccz4':{1:36,2:23,4:25}}
for c in('z4c','ccz4','d18'):
    at={}
    for rho in(1,2,4):
        q=run(f'gowdy-expanding_{rho}_{c}_0.05_1_0.25_45_algebraic_kscale=option')
        if q is None: print(f'   {c} rho={rho}: not run'); continue
        s,crash=q; end=next((t+1 for t,_,rel in s if rel>1),s[-1][0]+1)
        for t,v,_ in s: at[rho,t+1]=v
        print(f'   {c} rho={rho}: relative error above 1 or last output at t={end:g}; last output t={s[-1][0]+1:g}',('3h asked %d -> '%EE[c][rho]+ok(end>=EE[c][rho])) if c in EE else '')
        if c in E and rho>1:
            for t in(5,10): print(f'      3i t={t}: {at[rho,t]:.3e}, D18 {E[c][rho,t]:.3e}, ratio {at[rho,t]/E[c][rho,t]:.2f} ->',ok(at[rho,t]<=2*E[c][rho,t]))
    if (2,5) in at and (4,5) in at: o=order(at[2,5],at[4,5]); print(f'   {c}: 3g order at t=5 {o:.2f}',ok(3.5<=o<=4.5) if c!='d18' else '(no mark)')
