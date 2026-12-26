# P1: random jets (not solutions, C != 0) through rhs_point; the time derivative of Q is put back as d_t d_t g and
# the compact form  R_ab - nabla_(a C_b) + gamma0 [ t_(a C_b) - 1/2 g_ab t^c C_c ] = 0,  C_a = H_a + Gamma_a  evaluated
# with own geometry; H_a = stored + F_a, F_a = mu_L log(gamma^p / N) t_a - mu_S g_ai N^i / N (Lindblom & Szilagyi 2009).
import sys, subprocess, numpy as np
from geom import *
A = '<SCRATCH>/areas/gh-sgb-cosmo'
rng = np.random.default_rng(20261225)
PAIRS = [(0,0),(0,1),(0,2),(0,3),(1,1),(1,2),(1,3),(2,2),(2,3),(3,3)]
S3 = [(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)]
def full(v):
    m = np.zeros(v.shape[:-1]+(4,4))
    for k,(a,b) in enumerate(PAIRS):
        m[...,a,b] = v[...,k]; m[...,b,a] = v[...,k]
    return m
def rand_metric(strong):
    # ADM parts: generic lapse, shift, metric
    N = rng.uniform(0.4, 1.6); s = 0.6 if strong else 0.1
    L = np.eye(3) + s*rng.uniform(-0.5,0.5,(3,3)); gam = L@L.T
    bu = s*rng.uniform(-1,1,3); bl = gam@bu
    g = np.zeros((4,4)); g[1:,1:] = gam; g[0,1:] = bl; g[1:,0] = bl; g[0,0] = -N*N + bl@bu
    return g
def Ffun(g, muL, muS, p):
    gam = g[1:,1:]; gi = np.linalg.inv(gam); bl = g[0,1:]; bu = gi@bl
    N = np.sqrt(bl@bu - g[0,0]); det = np.linalg.det(gam)
    t = np.array([-N,0,0,0], dtype=complex)
    return muL*np.log(det**p/N)*t - muS*(g[:,1:]@bu)/N
cases = []; lines = []
for n in range(400):
    g = rand_metric(n%2==0)
    q = rng.normal(0,0.5,10); dgs = rng.normal(0,0.5,(3,10)); ddg = rng.normal(0,0.7,(6,10)); dq = rng.normal(0,0.7,(3,10))
    h = rng.normal(0,0.5,4); dh = rng.normal(0,0.5,(3,4))
    par = [0.0,0,0,0.5,0,0,0] if n<50 else [rng.uniform(0,3), rng.uniform(-2,2) if n>=100 else 0, rng.uniform(-2,2) if n>=100 else 0, rng.uniform(0.1,1.0), *rng.normal(0,0.4,3)]
    gv = np.array([g[a,b] for a,b in PAIRS])
    u = np.concatenate([gv,q,h])
    cases.append((par,g,u,dgs,ddg,dq,dh))
    lines.append(' '.join(repr(float(x)) for x in np.concatenate([par,[0.0],u,dgs.ravel(),ddg.ravel(),dq.ravel(),dh.ravel()])))
open(A+'/p1_in.txt','w').write('\n'.join(lines)+'\n')
subprocess.run(['<TARGET>/release/probe-ghsgb-1', A+'/p1_in.txt', A+'/p1_out.txt'], check=True)
out = np.loadtxt(A+'/p1_out.txt')
worst = {'eq':0,'eq_nodamp':0,'dg':0,'h':0,'C':0,'H':0}; sign = 0; wo_t=0
for (par,g,u,dgs,ddg,dq,dh),r in zip(cases,out):
    gam0,muL,muS,p,*v = par; v = np.array(v)
    # assemble the space-time jet with the code's d_t Q
    DG = np.zeros((4,4,4)); DG[0] = full(u[10:20]); DG[1:] = full(dgs)
    DD = np.zeros((4,4,4,4)); DD[0,0] = full(r[10:20])
    for i in range(3): DD[0,i+1] = DD[i+1,0] = full(dq[i])
    for k,(i,j) in enumerate(S3): DD[i+1,j+1] = DD[j+1,i+1] = full(ddg[k])
    gi,dgi,Gl,dGl,G,dG = christoffel(g,DG,DD)
    Ric = ricci(riemann(G,dG))
    tr = np.einsum('bc,abc->a',gi,Gl); dtr = np.einsum('ebc,abc->ea',dgi,Gl)+np.einsum('bc,eabc->ea',gi,dGl)
    F = Ffun(g.astype(complex),muL,muS,p).real; dF = np.array([Ffun(g+1e-30j*DG[c],muL,muS,p).imag/1e-30 for c in range(4)])
    H = u[20:24]+F; dhs = np.zeros((4,4)); dhs[1:] = dh; dhs[0] = -v@dh; dH = dhs+dF
    C = H+tr; dC = dH+dtr
    nC = dC-np.einsum('cab,c->ab',G,C)
    N = 1/np.sqrt(-gi[0,0]); td = np.array([-N,0,0,0]); tu = gi@td
    sym = 0.5*(nC+nC.T)
    dampt = gam0*(0.5*(np.outer(td,C)+np.outer(C,td))-0.5*g*(tu@C))
    E = Ric-sym+dampt
    # size of the terms: the second time derivative's part of the Ricci tensor
    scale = np.abs(Ric).max()+np.abs(sym).max()+np.abs(dampt).max()
    worst['eq'] = max(worst['eq'], np.abs(E).max()/scale)
    if gam0>0.5: worst['eq_nodamp'] = max(worst['eq_nodamp'], np.abs(Ric-sym-dampt).max()/scale)
    worst['dg'] = max(worst['dg'], np.abs(r[:10]-u[10:20]).max())
    worst['h'] = max(worst['h'], np.abs(r[20:24]-dhs[0]).max())
    worst['C'] = max(worst['C'], np.abs(r[24:28]-C).max()/(np.abs(H).max()+np.abs(tr).max()))
    worst['H'] = max(worst['H'], np.abs(r[28:32]-H).max()/np.abs(H).max())
print('P1 GH: 400 random jets (300 with damping, random velocity and damped-wave gauge)')
print('  worst relative residual of R_ab - nabla_(a C_b) + g0[t_(a C_b) - g_ab t.C/2]: %.2e' % worst['eq'])
print('  the same with the damping sign reversed (control, must be O(1)):               %.2e' % worst['eq_nodamp'])
print('  d_t g - Q: %.1e, d_t H + v.dH: %.1e, C_a (own - code)/scale: %.1e, H_a incl. F_a: %.1e' % (worst['dg'],worst['h'],worst['C'],worst['H']))
