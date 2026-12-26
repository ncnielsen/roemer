"""new-checks-0.15/judge.py: does it catch what the self-test of its repaired copy (blind-checks-0.15) catches?"""
import sys,os,io,contextlib,shutil
sys.dont_write_bytecode=True
W='<REPO>/verification/new-checks-0.15'
sys.path.insert(0,W); import judge as J
D=os.path.join(os.path.dirname(os.path.abspath(__file__)),'d')
def put(p,lines):
    p=os.path.join(D,p); os.makedirs(os.path.dirname(p),exist_ok=True); open(p,'w').write('\n'.join(lines)+'\n')
def run(check):
    J.TALLY.clear(); b=io.StringIO()
    with contextlib.redirect_stdout(b): check(D)
    return [t[3] for t in J.TALLY.values()],[l for l in b.getvalue().splitlines() if ' MISSED' in l or 'NOT RUN' in l]
def collapsing(nan=None,cut=None,small=1.0):
    shutil.rmtree(D,ignore_errors=True)
    for f in('z4c','ccz4'):
        for r in(1,2,4):
            rows=[]
            for T in range(0,1001):
                v=(J.COLLAPSING[f]['late'][r] if T>909 else J.COLLAPSING[f]['whole'][r])*(1.0 if r!=1 else 1.0)
                if nan and (f,r)==nan[0] and T in nan[1]: v=float('nan')
                rows.append(f'{T},{v!r}')
            if cut==(f,r): rows=rows[:950]
            put(f'collapsing/gowdy-collapsing_{r}_{f}_0.05_1_0.25_1000_specified.csv',['T,linf_g']+rows)
    return run(J.collapsing)
print('good      ',collapsing()[0])
print('NaN in the error of g_xx, Z4c rho 4, T=950..999 :',*collapsing(nan=(('z4c',4),range(950,1000))))
print('NaN in the error of g_xx, Z4c rho 4, T=100..999 :',*collapsing(nan=(('z4c',4),range(100,1000))))
print('cut at 949:',*collapsing(cut=('z4c',4)))
def waves(nan=None,refnan=False):
    shutil.rmtree(D,ignore_errors=True)
    for a,(t,*pts) in J.WAVES.items():
        w=float(a)/2
        for kind in('plain','shifted'):
            for n in pts: put(f'waves/ref_{a}_{n}_{t}_2_{kind}.csv',['# T']+[f'{T} 0.9 1.1 0.9 1.1 0.9 {"nan" if refnan and T>50 else 1.1} 1' for T in range(0,t+1,2)])
            for r in(1,2,4):
                d={1:.5,2:.16,4:.01}[r]*w
                put(f"waves/{'shifted-' if kind=='shifted' else ''}gauge-wave-{a}_{r}_z4c_0.02_0_0.25_{t}_puncture-ch_every=2.csv",['T,alpha_min,alpha_max']+[f'{T},{0.9 if not(nan and r==4 and T>60) else float("nan")},{1.1+(d if T==60 else 0)}' for T in range(0,t+1,2)])
    return run(J.waves)
print('waves good',waves()[0])
print('waves: smallest lapse NaN for T>60 at rho 4:',*waves(nan=True))
print('waves: reference NaN for T>50              :',*waves(refnan=True))
