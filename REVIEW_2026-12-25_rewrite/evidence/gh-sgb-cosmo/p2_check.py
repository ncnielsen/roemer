# P2a: random jets through sgb::equations::second_time_derivatives; own field equations (Bianchi-checked in bianchi.py)
#   R_ab - d_a phi d_b phi + Q_ab - g_ab Q/2 - [Phat_ab - g_ab Phat/2] - kappa/2 (n_a C_b + n_b C_a - (1+rho) n.C g_ab) = 0
#   box phi + beta' GB = 0,  Q_ab = 8 P_acbd B^cd,  Phat_ab = gh_(a^d nabla_|d| C_b) - gh_ab div C / 2,  C_c = H_c + gt^ab G_cab
import sys, subprocess, numpy as np
from geom import *
A='<SCRATCH>/areas/gh-sgb-cosmo'; EXE='<TARGET>/release/probe-ghsgb-2'
def run(rows,tag):
    open(f'{A}/{tag}_in.txt','w').write('\n'.join(' '.join(repr(float(x)) for x in r) for r in rows)+'\n')
    subprocess.run([EXE,f'{A}/{tag}_in.txt',f'{A}/{tag}_out.txt'],check=True)
    return np.atleast_2d(np.loadtxt(f'{A}/{tag}_out.txt'))
PAIRS=[(0,0),(0,1),(0,2),(0,3),(1,1),(1,2),(1,3),(2,2),(2,3),(3,3)]
def lowered(Rud,g): return np.einsum('ae,ebcd->abcd',g,Rud)
def residual(par,g,dg,ddg,dph,ddph,hh,dh):
    At,Ah,kap,rho,b1,b2=par
    gi,dgi,Gl,dGl,G,dG=christoffel(g,dg,ddg)
    Rud=riemann(G,dG); Rd=lowered(Rud,g); Ric=ricci(Rud); Rs=np.einsum('ab,ab',gi,Ric)
    up=np.einsum('ae,bf,cg,dh,efgh->abcd',gi,gi,gi,gi,Rd); GB=np.einsum('abcd,abcd',Rd,up)-4*np.einsum('ab,ac,bd,cd',Ric,gi,gi,Ric)+Rs**2
    hess=ddph-np.einsum('eab,e->ab',G,dph); B=b1*hess+b2*np.outer(dph,dph); Bu=gi@B@gi
    P=Rd-(np.einsum('ac,bd->abcd',g,Ric)-np.einsum('ad,bc->abcd',g,Ric)-np.einsum('bc,ad->abcd',g,Ric)+np.einsum('bd,ac->abcd',g,Ric))+Rs/2*(np.einsum('ac,bd->abcd',g,g)-np.einsum('ad,bc->abcd',g,g))
    Q=8*np.einsum('acbd,cd->ab',P,Bu); Qt=Q-g*np.einsum('ab,ab',gi,Q)/2
    N=1/np.sqrt(-gi[0,0]); nd=np.array([-N,0,0,0]); nu=gi@nd
    # derivative of n^a: n^a = -N g^a0, N = (-g^00)^(-1/2)
    dN=0.5*N**3*dgi[:,0,0]; dnu=-(np.outer(dN,gi[:,0])+N*dgi[:,:,0])
    gt=gi-At*np.outer(nu,nu); dgt=dgi-At*(np.einsum('ca,b->cab',dnu,nu)+np.einsum('a,cb->cab',nu,dnu)); gh=gi-Ah*np.outer(nu,nu)
    C=hh+np.einsum('ab,cab->c',gt,Gl); dC=dh+np.einsum('eab,cab->ec',dgt,Gl)+np.einsum('ab,ecab->ec',gt,dGl); nC=dC-np.einsum('edc,e->dc',G,C)
    div=np.einsum('dc,dc',gi,nC); ghm=g@gh   # gh_a^d
    ghd=g@gh@g; X=ghm@nC; Ph=0.5*(X+X.T)-0.5*ghd*div; Pht=Ph-g*np.einsum('ab,ab',gi,Ph)/2
    damp=0.5*kap*(np.outer(nd,C)+np.outer(C,nd)-(1+rho)*(nu@C)*g)
    E=Ric-np.outer(dph,dph)+Qt-Pht-damp; S=np.einsum('ab,ab',gi,hess)+b1*GB
    scale=max(np.abs(Ric).max(),np.abs(Qt).max(),np.abs(Pht).max(),np.abs(damp).max())
    return E,S,scale,np.abs(gi*hess).sum()+abs(b1)*np.abs(np.einsum('abcd,abcd->abcd',Rd,up)).sum(),GB,Rs,C,np.abs(Qt).max()/np.abs(Ric).max()
def row(par,g,dg,ddg,dph,ddph,hh,dh): return np.concatenate([par,g.ravel(),dg.ravel(),ddg.ravel(),dph,ddph.ravel(),hh,dh.ravel()])
def symm(rng,shape,s):
    m=rng.normal(0,s,shape+(4,4)); return 0.5*(m+np.swapaxes(m,-1,-2))
def rand_metric(rng,s):
    N=rng.uniform(0.5,1.5); L=np.eye(3)+s*rng.uniform(-0.5,0.5,(3,3)); gam=L@L.T; bu=s*rng.uniform(-1,1,3); bl=gam@bu
    g=np.zeros((4,4)); g[1:,1:]=gam; g[0,1:]=bl; g[1:,0]=bl; g[0,0]=-N*N+bl@bu; return g
if __name__=='__main__':
    rng=np.random.default_rng(77); cases=[]
    for n in range(400):
        g=rand_metric(rng,0.6 if n%2 else 0.1); dg=symm(rng,(4,),0.3); dd=symm(rng,(4,4),0.4); dd=0.5*(dd+np.swapaxes(dd,0,1)); dd[0,0]=0
        dph=rng.normal(0,0.4,4); ddph=symm(rng,(),0.5); ddph[0,0]=0; hh=rng.normal(0,0.4,4); dh=rng.normal(0,0.4,(4,4))
        if n<100: par=[0,0,0,0,rng.uniform(-0.05,0.05),0]
        elif n<200: par=[rng.uniform(0,0.5),rng.uniform(0,0.8),rng.uniform(-2,0),rng.uniform(-0.5,0.5),0,0]
        else: par=[rng.uniform(0,0.5),rng.uniform(0,0.8),rng.uniform(-2,0),rng.uniform(-0.5,0.5),rng.uniform(-0.05,0.05),rng.uniform(-0.1,0.1)]
        cases.append((np.array(par,float),g,dg,dd,dph,ddph,hh,dh))
    out=run([row(*c) for c in cases],'p2a'); w=np.zeros(5); share=[]; bad=0; wflip=0
    for c,o in zip(cases,out):
        if not np.isfinite(o[:11]).all(): bad+=1; continue
        par,g,dg,dd,dph,ddph,hh,dh=c; dd=dd.copy(); ddph=ddph.copy()
        for k,(a,b) in enumerate(PAIRS): dd[0,0,a,b]=o[k]; dd[0,0,b,a]=o[k]
        ddph[0,0]=o[10]
        E,S,sc,ssc,GB,Rs,C,sh=residual(par,g,dg,dd,dph,ddph,hh,dh); share.append(sh)
        w[0]=max(w[0],np.abs(E).max()/sc); w[1]=max(w[1],abs(S)/ssc); w[2]=max(w[2],np.abs(o[11:15]-C).max()/np.abs(hh).max())
        p2=par.copy(); p2[4]*=-1; p2[5]*=-1
        E2=residual(p2,g,dg,dd,dph,ddph,hh,dh)[0]; wflip=max(wflip,np.abs(E2).max()/sc)
    print('P2a sGB: %d random jets, %d not solvable; Gauss-Bonnet terms / Ricci terms: median %.2g, largest %.2g'%(len(cases),bad,np.median(share),max(share)))
    print('  worst relative residual: metric equation %.1e, scalar equation %.1e, constraint %.1e; coupling sign reversed (control) %.1e'%(w[0],w[1],w[2],wflip))
