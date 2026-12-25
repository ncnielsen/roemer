"""Marks 2a to 2d of ../../plan_repairs.md. usage: judge_part2.py OUT_DIR REF_DIR"""
import sys,math
out,ref=sys.argv[1:3]
def rd(f): return [[float(v) for v in l.split()] for l in open(f) if l[0]!='#']
def run(f):
    r=[]
    for l in open(f):
        if l[0]=='#': print('   ',f,l.strip())
        elif l[0] not in 'TP': q=l.split(','); r.append([float(q[0]),float(q[3]),float(q[4]),float(q[5]),float(q[6])])
    return r
for A,T,ev,N,lim in((.02,1000,10,(200,400),.05),(.07,120,2,(400,800),.02)):
    for kind in('plain','shifted'):
        a,b=(rd(f'{ref}/ref_{A}_{kind}_{n}.txt') for n in N); w=A/2
        good=[max(abs(p[i]-q[i]) for i in range(1,7))/w for p,q in zip(a,b)]
        end=next((p[0] for p,g in zip(b,good) if g>1e-3),None); I=max(abs(q[7]/b[0][7]-1) for q in b)
        T1=T if end is None else end-ev
        print(f'{kind} A={A}: 2a reference: largest N/2N difference {max(good):.1e} of the wave, used to T={T1:g} of {T}, integral {I:.1e} ->','PASS' if end is None and I<1e-6 and len(b)==round(T/ev)+1 else 'LIMITED/FAIL')
        big={}
        for k,r in enumerate((1,2,4)):
            f=('shifted-' if kind=='shifted' else '')+f'gauge-wave-{A}_{r}_z4c_0.02_0_0.25_{T}_puncture-ch_every={ev}.csv'
            s=run(f'{out}/{f}'); d=[max(abs(p[1]-q[1+2*k]),abs(p[2]-q[2+2*k])) for p,q in zip(s,b) if p[0]<=T1]
            assert all(abs(p[0]-q[0])<1e-9 for p,q in zip(s,b)) and len(d)==round(T1/ev)+1,(f,len(d))
            big[r]=max(d); print(f'   rho={r}: largest difference {max(d):.3e} = {100*max(d)/w:.2f} % of the wave, at T={s[d.index(max(d))][0]:g}; lapse range at the end {(s[len(d)-1][2]-s[len(d)-1][1])/2/w:.3f} (reference {(b[len(d)-1][2+2*k]-b[len(d)-1][1+2*k])/2/w:.3f}) of the wave; gtyy-1 {s[len(d)-1][3]:.4f} .. {s[len(d)-1][4]:.4f}')
        o=math.log2(big[2]/big[4]); m='2b' if A==.02 else '2c'
        print(f'   {m} rho=4 {100*big[4]/w:.2f} % (limit {100*lim:g} %) ->','PASS' if big[4]<=lim*w else 'FAIL',f'| 2d order {o:.2f} ->','PASS' if 3.5<=o<=4.5 else 'FAIL')
