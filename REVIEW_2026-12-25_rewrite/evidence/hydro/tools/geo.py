# Independent check of the Valencia equations: everything from the 4-metric, T^{mu nu} = rho h u u + p g, and grad n.
import numpy as np, subprocess, sys
A='<SCRATCH>/areas/hydro'
rng=np.random.default_rng(12345)
P=[(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)]
def full(s): 
    m=np.zeros((3,3),dtype=s.dtype)
    for c,(i,j) in enumerate(P): m[i,j]=m[j,i]=s[c]
    return m
N=2000
cases=[]
for n in range(N):
    Gam=rng.uniform(4/3,2.0)
    Q,_=np.linalg.qr(rng.normal(size=(3,3))); lam=10**rng.uniform(-0.5,1.0,3)
    g=Q@np.diag(lam)@Q.T
    g6=np.array([g[i,j] for i,j in P]); K6=rng.normal(size=6)
    al=rng.uniform(0.1,1.3); be=rng.normal(size=3)*0.5
    da=rng.normal(size=3); db=rng.normal(size=(3,3)); dg=rng.normal(size=(3,6))
    v=rng.normal(size=3); vm=np.sqrt(v@g@v); W=10**rng.uniform(0,1.5); s=np.sqrt(1-1/W**2) if n%5 else 0.0
    v=v/vm*s
    rho=10**rng.uniform(-12,0); p=rho*10**rng.uniform(-8,1)
    cases.append(np.concatenate([[Gam],g6,K6,[al],be,da,db.ravel(),dg.ravel(),[rho],v,[p]]))
X=np.array(cases); assert X.shape[1]==52
X.tofile(A+'/geo_in.bin')
subprocess.run([A+'/target/release/hyd','geo',A+'/geo_in.bin',A+'/geo_out.bin'],check=True)
R=np.fromfile(A+'/geo_out.bin').reshape(N,-1)
def fourmetric(g,al,be):
    bl=g@be; G=np.zeros((4,4)); G[0,0]=-al**2+be@bl; G[0,1:]=bl; G[1:,0]=bl; G[1:,1:]=g; return G
def state(w,Gam,G,GI,al,be,sg):
    # w=(rho,v^i,p), complex allowed; returns densities U (5) and fluxes F (3x5), T^{mu nu}
    rho,v,p=w[0],w[1:4],w[4]; g=G[1:,1:]
    W=1/np.sqrt(1-v@g@v); u=np.zeros(4,dtype=w.dtype); u[0]=W/al; u[1:]=W*(v-be/al)
    h=1+Gam/(Gam-1)*p/rho; T=rho*h*np.outer(u,u)+p*GI
    n=np.array([-al,0,0,0]); J=-T@n      # J^mu = -T^{mu nu} n_nu
    Tm=T@G                               # T^mu_nu
    sq=al*sg
    U=np.concatenate([[sq*rho*u[0]],sq*Tm[0,1:],[sq*J[0]-sq*rho*u[0]]])
    F=[np.concatenate([[sq*rho*u[1+a]],sq*Tm[1+a,1:],[sq*J[1+a]-sq*rho*u[1+a]]]) for a in range(3)]
    return U,F,T
err={}
def note(k,a,b,sc=None):
    a=np.atleast_1d(a);b=np.atleast_1d(b)
    sc=np.max(np.abs(b)) if sc is None else sc
    e=np.max(np.abs(a-b))/(sc if sc>0 else 1); err.setdefault(k,[]).append(e)
for n in range(N):
    c=X[n]; r=R[n]; Gam=c[0]; g=full(c[1:7]); K=full(c[7:13]); al=c[13]; be=c[14:17]; da=c[17:20]; db=c[20:29].reshape(3,3); dg=np.array([full(c[29+6*i:35+6*i]) for i in range(3)])
    w=c[47:52]; G=fourmetric(g,al,be); GI=np.linalg.inv(G); sg=np.sqrt(np.linalg.det(g))
    U,F,T=state(w,Gam,G,GI,al,be,sg)
    scU=abs(U[4])+abs(U[0])
    note('D',r[0],U[0]); note('S',r[1:4],U[1:4],scU); note('tau',r[4],U[4],scU)
    # 4-metric derivatives
    dG=np.zeros((4,4,4))
    for k in range(3):
        dG[1+k,1:,1:]=dg[k]; b=dg[k]@be+g@db[k]; dG[1+k,0,1:]=b; dG[1+k,1:,0]=b
        dG[1+k,0,0]=-2*al*da[k]+be@dg[k]@be+2*be@g@db[k]
    gt=-2*al*K+np.einsum('k,kij->ij',be,dg)+np.einsum('kj,ik->ij',g,db)+np.einsum('ik,jk->ij',g,db)
    at,bt=rng.normal(),rng.normal(size=3)            # must drop out
    dG[0,1:,1:]=gt; b=gt@be+g@bt; dG[0,0,1:]=b; dG[0,1:,0]=b; dG[0,0,0]=-2*al*at+be@gt@be+2*be@g@bt
    sq=al*sg
    mom=np.array([0.5*sq*np.sum(T*dG[1+j]) for j in range(3)])
    Gl=0.5*(np.einsum('mln->lmn',dG)+np.einsum('nlm->lmn',dG)-dG)  # Gamma_{l mn}
    Gu=np.einsum('sl,lmn->smn',GI,Gl); nl=np.array([-al,0,0,0]); dn=np.zeros((4,4)); dn[0,0]=-at; dn[1:,0]=-da
    gradn=dn-np.einsum('smn,s->mn',Gu,nl); en=-sq*np.sum(T*gradn)
    s0=5+3*7
    Tsc=sq*np.sum(np.abs(T))*max(1,np.max(np.abs(dG)))
    note('src mom',r[s0+1:s0+4],mom,Tsc); note('src energy',r[s0+4],en,Tsc); note('src D',r[s0],0.0,1)
    note('src mom (own size)',r[s0+1:s0+4],mom); note('src energy (own size)',r[s0+4],en)
    # speeds by the complex-step Jacobian
    h=1e-30; JU=np.zeros((5,5)); JF=np.zeros((3,5,5))
    for j in range(5):
        wc=w.astype(complex); st=h*(abs(w[j]) if j in (0,4) else 1.0); wc[j]+=1j*st
        Uc,Fc,_=state(wc,Gam,G.astype(complex),GI.astype(complex),al,be,sg)
        JU[:,j]=Uc.imag/st*(abs(w[j]) if j in(0,4) else 1.0)
        for a in range(3): JF[a][:,j]=Fc[a].imag/st*(abs(w[j]) if j in (0,4) else 1.0)
    for a in range(3):
        o=5+7*a; note('flux',r[o:o+5],F[a],np.max(np.abs(F[a]))+scU*0)
        ev=np.sort(np.linalg.eigvals(np.linalg.solve(JU,JF[a])).real)
        gu=np.sqrt(np.linalg.inv(g)[a,a])*al
        note('speeds',np.array([r[o+5],r[o+6]]),np.array([ev[0],ev[-1]]),gu)
    # Eulerian projections
    nu=np.concatenate([[1/al],-be/al]); nl=np.array([-al,0,0,0]); pr=np.eye(4)+np.outer(nu,nl)  # P^m_n
    E=nl@T@nl; Tl=G@T@G; Si=-(pr.T@Tl@nu)[1:]; Sij=(pr.T@Tl@pr)[1:,1:]; tr=np.sum(np.linalg.inv(g)*Sij)
    for name,off in (('points',s0+5),('cells',s0+5+11)):
        s=r[off:off+11]; note('E '+name,s[0],E,E); note('S_i '+name,s[1:4],Si,E*np.sqrt(np.max(np.diag(g)))); note('S_ij '+name,s[4:10],np.array([Sij[i,j] for i,j in P]),np.max(np.abs(Sij))); note('S '+name,s[10],tr,abs(tr))
for k,v in err.items():
    v=np.array(v); print(f'{k:24s} median {np.median(v):.1e}  largest {v.max():.1e}  (case {v.argmax()})')
