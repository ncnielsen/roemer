import copy,os,math
from gen import *
D=os.path.join(os.path.dirname(os.path.abspath(__file__)),'d'); G=good()
C=dict(T=0,phase=1,dF1=2,F0=3,linf=4,rel=5,tt=6,amin=7,amax=8,Hinf=9,H2=10)
def case(name,must,change,crash={}):
    S={k:[list(x) for x in v] for k,v in G.items()}; change(S); write(D,S,crash); c,o,e=judge(D)
    last=o.splitlines()[-1] if o else ''; nf=last.split(',')[-1].strip() if 'marks' in last else 'TRACEBACK '+e.strip().splitlines()[-1]
    verdict='caught' if not nf.startswith('0 ') else 'NOT CAUGHT'
    print(f'{verdict:11s} exit {c}  {last or nf}   <- {name}')
def cut(S,k,T): S[k]=[x for x in S[k] if x[0]<=T]
def setc(S,k,c,fn):
    for x in S[k]: x[C[c]]=fn(x[0],x[C[c]])
W='1_1_0.25_1000_specified'
def nothing(S): S.clear()
case('no file at all',1,nothing)
def z4conly(S):
    for k in list(S):
        if '_ccz4_' in k: del S[k]
case('all 36 CCZ4 files missing',1,z4conly)
case('one file of row 8 missing (Z4c rho 4)',1,lambda S:S.pop('gowdy-collapsing_4_z4c_0.05_1_0.25_1000_specified'))
def cut4b(S):
    for r in R: cut(S,f'gauge-wave-0.1_{r}_z4c_{W}',101)
case('4b: Z4c gauge wave 0.1 stops at T=101 for every rho (killed, no crash line); asked 145,190,300',1,cut4b)
def cut7(S):
    for r in R:
        for s in('z4c','ccz4'): cut(S,f'gowdy-expanding_{r}_{s}_0.05_1_0.25_45_algebraic',9)
case('7c: expanding Gowdy stops at t=10 (killed, no crash line); asked 18..36',1,cut7)
def sign(S):
    for k in S:
        if k.startswith('linear-wave'): setc(S,k,'phase',lambda T,v:-v)
case('2a: linear wave runs AHEAD by the theoretical lag',1,sign)
def lapse5(S):
    for r in R: setc(S,f'shifted-gauge-wave-0.01_{r}_z4c_0.02_0_0.25_1000_puncture-ch','amax',lambda T,v:1+.05*(1+T/1000))
case('5c: lapse wave doubles in the shifted wave 0.01 (row 3 fails on 1.17x)',1,lapse5)
def nanmid(S):
    for x in S['gowdy-collapsing_4_z4c_0.05_1_0.25_1000_specified']:
        if 950<=x[0]<=960: x[C['linf']]=float('nan')
case('8b: NaN in the error of g_xx at T=950..960',1,nanmid)
def nanend(S):
    for x in S[f'gauge-wave-0.01_4_z4c_0.02_0_0.25_1000_puncture-ch'][500:]: x[C['linf']]=float('nan')
case('3d: error NaN from T=500 on in the puncture gauge (no crash line)',1,nanend)
def nansh(S):
    for r in R:
        for x in S[f'shifted-gauge-wave-0.1_{r}_ccz4_{W}']:
            if x[0]>900: x[C['linf']]=float('nan')
case('6a: CCZ4 error NaN after T=900',1,nansh)
def big6(S):
    for r in R:
        for x in S[f'shifted-gauge-wave-0.1_{r}_ccz4_{W}']:
            if x[0]>900: x[C['linf']]=1e6
case('6a: CCZ4 error of g_xx is 1e6 after T=900 (plan: L_inf above 1 is a crash)',1,big6)
def big4(S):
    for r in R:
        for x in S[f'gauge-wave-0.1_{r}_ccz4_{W}']:
            if x[0]>300: x[C['linf']]=x[C['tt']]=1e6
case('4a: CCZ4 error of g_xx and g_tt is 1e6 after T=300',1,big4)
def big5(S):
    for r in R:
        for x in S[f'shifted-gauge-wave-0.01_{r}_ccz4_{W}']:
            if x[0]>900 or r==1: x[C['linf']]=1e6
case('5a: CCZ4 error 1e6 after T=900 (rho 1: always)',1,big5)
def big8(S):
    for x in S['gowdy-collapsing_4_z4c_0.05_1_0.25_1000_specified']:
        if 891<=x[0]<=909: x[C['linf']]=3.6e-4
case('8b: Z4c rho 4 error 29x the late mark at T=891..909, i.e. t=901..919 (plan: t > 900)',1,big8)
def h7(S):
    for r in R:
        for s in('z4c','ccz4'):
            for x in S[f'robust-stability_{r}_{s}_0_0_0.5_1000_specified']: x[C['H2']]=x[C['Hinf']]=1.0
case('1d: constraint violation 1 in the noise test',0,h7)
case('swap: Z4c files hold CCZ4 numbers x1',0,lambda S:None)
