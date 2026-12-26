"""Invented data that meet every mark of verification/ten-checks/scripts/judge.py; then one fault at a time."""
import math,os,sys,subprocess,shutil
J='<REPO>/verification/ten-checks/scripts/judge.py'
HEAD='T,phase,dF1,F0_over_A,linf_g,rel_g,linf_gtt,alpha_min,alpha_max,H_linf,H_l2,rhs_diff,conformal_gyy'
R=(1,2,4); pi=math.pi
def f(p): return p
def rows(tend,every,col):
    out=[]
    for k in range(round(tend/every)+1):
        T=k*every; d=dict(phase=0,dF1=0,F0=0,linf=1e-6,rel=1e-6,tt=1e-6,amin=.99,amax=1.01,Hinf=1e-6,H2=1e-6)
        for c,v in col.items(): d[c]=v(T) if callable(v) else v
        out.append([T]+[d[c] for c in('phase','dF1','F0','linf','rel','tt','amin','amax','Hinf','H2')]+[0,0])
    return out
def good():
    S={}
    paper={0:{1:9.88e-10,2:2.58e-10,4:6.64e-11},1:{1:1.10e-9,2:2.89e-10,4:7.33e-11}}
    W='1_1_0.25_1000_specified'; P='0.02_0_0.25_1000_puncture-ch'
    k0=2*pi
    for r in R:
        q=(2/r)**4
        for s in('z4c','ccz4'):
            for k in(0,1): S[f'robust-stability_{r}_{s}_0_{k}_0.1_10_specified_0.02']=rows(10,.02,dict(linf=paper[k][r]))
            S[f'robust-stability_{r}_{s}_0_0_0.5_1000_specified']=rows(1000,1,dict(linf=lambda T:1e-10*(1+T)))
            h=.02/r; ph=k0*1000*(k0*h)**4*(1/180+.25**4/120); am=-math.expm1(-1000*(.8*(2*math.sin(k0*h/2))**6/(64*h)+k0*(k0*h)**5*.25**5/144))
            for full in('_full',''): S[f'linear-wave_{r}_{s}_0.8_1_0.25_1000_specified{full}']=rows(1000,1,dict(phase=lambda T,ph=ph:-ph*T/1000,dF1=lambda T,am=am:am*T/1000,F0=.01))
            S[f'gauge-wave-0.01_{r}_{s}_{W}']=rows(1000,1,dict(phase=lambda T,q=q:-.7*q*(T/1000)**3,linf=lambda T,q=q:1e-3*q*T/1000))
            S[f'gauge-wave-0.1_{r}_{s}_{W}']=rows(1000,1,dict(phase=lambda T,q=q:-(.58*q*T/200 if T<=200 else 4.0*q*T/1000),dF1=lambda T,q=q:6.6e-3*q*T/300,tt=lambda T,q=q:7e-3*q*T/100*(.5 if s=='z4c' else 1)*(1 if T<=100 else .1),linf=lambda T,q=q:1e-4*q))
            S[f'shifted-gauge-wave-0.01_{r}_{s}_{W}']=rows(1000,1,dict(phase=lambda T,q=q:-.07*q*T/900,dF1=lambda T,q=q:1e-4*q*T/900,linf=lambda T,q=q:1e-4*q*(1+T)/1000))
            S[f'shifted-gauge-wave-0.1_{r}_{s}_{W}']=rows(1000,1,dict(phase=lambda T,q=q:-.3*q*T/300,dF1=lambda T,q=q:1.5e-2*q*T/300,linf=lambda T,q=q:1e-4*q*(1+T)/1000))
            for rest in('0.05_1_0.25_45_algebraic','0.05_1_0.25_1000_specified'):
                S[f'gowdy-expanding_{r}_{s}_{rest}']=rows(44,1,dict(linf=lambda T,q=q:3e-3*q*(.1+T/4)**2))
            S[f'gowdy-collapsing_{r}_{s}_0.05_1_0.25_1000_specified']=rows(1000,1,dict(linf=lambda T,q=q:1.9e-4*q if T>500 else 6e-3*q))
        S[f'robust-stability_{r}_z4c_0.02_0.02_0.5_1000_puncture-ch']=rows(1000,1,dict(H2=lambda T:1e-9/(1+T)))
        for t in('gauge-wave-0.01','gauge-wave-0.1','shifted-gauge-wave-0.01','shifted-gauge-wave-0.1'):
            S[f'{t}_{r}_z4c_{P}']=rows(1000,1,dict(amin=lambda T:1-.05*math.exp(-T/100),amax=lambda T:1+.05*math.exp(-T/100)))
    return S
def write(D,S,crash={}):
    shutil.rmtree(D,ignore_errors=True); os.makedirs(D)
    for n,rs in S.items():
        with open(f'{D}/{n}.csv','w') as o:
            o.write(HEAD+'\n'); o.writelines(','.join(repr(v) for v in x)+'\n' for x in rs)
            if n in crash: o.write(f'# crash: non-finite at T = {crash[n]}\n')
def judge(D):
    p=subprocess.run([sys.executable,J,D],capture_output=True,text=True); return p.returncode,p.stdout,p.stderr
if __name__=='__main__':
    D=os.path.join(os.path.dirname(os.path.abspath(__file__)),'d')
    G=good(); write(D,G); c,o,e=judge(D); print('good data:',c,o.splitlines()[-1] if o else '',e[-300:]); print('\n'.join(l for l in o.splitlines() if 'FAIL' in l)[:1500])
