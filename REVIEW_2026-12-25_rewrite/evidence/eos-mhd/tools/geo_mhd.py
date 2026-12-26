# Ideal GRMHD from the 4-metric and the field tensor only, against the probe (areas/eos-mhd/mag geo).
import sys, subprocess; sys.path.insert(0,'<SCRATCH>/areas/hydro/py')
import numpy as np
A='<SCRATCH>/areas/eos-mhd'
P=[(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)]
rng=np.random.default_rng(20261225)
def full(s):
    m=np.zeros((3,3),dtype=np.asarray(s).dtype)
    for c,(i,j) in enumerate(P): m[i,j]=m[j,i]=s[c]
    return m
def pack(m): return [m[i,j] for i,j in P]
N=3000; X=[]
for n in range(N):
    Q,_=np.linalg.qr(rng.normal(size=(3,3))); ev=np.exp(rng.uniform(np.log(0.3),np.log(10),3)); g=Q@np.diag(ev)@Q.T; g=(g+g.T)/2
    K=rng.normal(size=6)*0.5; al=np.exp(rng.uniform(np.log(0.1),0)); be=rng.normal(size=3)*0.3
    da=rng.normal(size=3); db=rng.normal(size=9); dg=rng.normal(size=18)
    W=1+np.exp(rng.uniform(np.log(1e-4),np.log(9))) ; rho=10**rng.uniform(-10,-2); p=rho*10**rng.uniform(-6,1)
    d=rng.normal(size=3); d/=np.sqrt(d@g@d); v=d*np.sqrt(1-1/W**2)
    sig=10**rng.uniform(-4,2); e=rng.normal(size=3); e/=np.sqrt(e@g@e)
    # B^2 so that b^2 = B^2/W^2+(B.v)^2 = sig*rho
    bv=e@g@v; B=e*np.sqrt(sig*rho/(1/W**2+bv**2))
    Gam=rng.choice([4/3,5/3,2.0]); X.append(np.concatenate([[Gam],pack(g),K,[al],be,da,db,dg,[rho],v,[p],B]))
X=np.array(X); X.tofile(A+'/geo_in.bin'); subprocess.run([A+'/target/release/probe-eos-mhd','geo',A+'/geo_in.bin',A+'/geo_out.bin'],check=True)
R=np.fromfile(A+'/geo_out.bin').reshape(N,-1); assert R.shape[1]==5+21+5+11
def levi(sq):
    e=np.zeros((4,4,4,4))
    import itertools
    for p in itertools.permutations(range(4)):
        s=np.linalg.det(np.eye(4)[list(p)]); e[p]=round(s)
    return e
LC=levi(1)
def state(Gam,G,GI,al,be,sg,w,B):
    # everything from u^mu and the dual tensor *F^{mu nu} = b^mu u^nu - b^nu u^mu with b solved from B^mu = -*F^{mu nu} n_nu and b.u = 0
    rho,v,p=w[0],w[1:4],w[4]; g=G[1:,1:]
    W=1/np.sqrt(1-v@g@v); u=np.concatenate([[W/al],W*(v-be/al)]); nl=np.array([-al,0,0,0]); 
    Bm=np.concatenate([[0*rho],B])
    # Bm = -(b^m (u.n) - (b.n) u^m)*s ; unknown b: linear system M b = Bm, M = -(u.n) 1 + u n
    M=-(u@nl)*np.eye(4)+np.outer(u,nl); ul=G@u
    b=np.linalg.lstsq(np.vstack([M,ul[None,:]]),np.concatenate([Bm,[0]]),rcond=None)[0] if not np.iscomplexobj(M) and not np.iscomplexobj(Bm) else np.linalg.solve(np.vstack([M,ul[None,:]]).T@np.vstack([M,ul[None,:]]),np.vstack([M,ul[None,:]]).T@np.concatenate([Bm,[0]]))
    return rho,p,W,u,b
def tensors(Gam,G,GI,al,be,sg,w,B):
    rho,p,W,u,b=state(Gam,G,GI,al,be,sg,w,B); b2=b@G@b; h=1+Gam/(Gam-1)*p/rho
    T=(rho*h+b2)*np.outer(u,u)+(p+b2/2)*GI-np.outer(b,b); D=np.outer(b,u)-np.outer(u,b)
    return rho,u,b,b2,h,T,D
def UF(Gam,G,GI,al,be,sg,w,B):
    rho,u,b,b2,h,T,D=tensors(Gam,G,GI,al,be,sg,w,B); sq=al*sg; Tm=T@G; J=al*T[:,0]
    U=np.concatenate([[sq*rho*u[0]],sq*Tm[0,1:],[sq*J[0]-sq*rho*u[0]]]); F=[np.concatenate([[sq*rho*u[1+a]],sq*Tm[1+a,1:],[sq*J[1+a]-sq*rho*u[1+a]]]) for a in range(3)]
    # induction: d_t(sq *F^{0i} s) + d_j(sq *F^{ji} s) = 0, sq *F^{i0} = sqrt(g) B^i
    return U,F,sq*D[1:,0],[sq*D[1:,1+a] for a in range(3)],T
w={}
def note(k,e,n):
    if e>w.get(k,(0,0))[0]: w[k]=(e,n)
over=[]; low=[]
for n in range(N):
    c=X[n]; r=R[n]; Gam=c[0]; g=full(c[1:7]); K=full(c[7:13]); al=c[13]; be=c[14:17]; da=c[17:20]; db=c[20:29].reshape(3,3); dg=[full(c[29+6*i:35+6*i]) for i in range(3)]
    pr=c[47:52]; B=c[52:55]; bl=g@be; G=np.zeros((4,4)); G[0,0]=-al**2+be@bl; G[0,1:]=G[1:,0]=bl; G[1:,1:]=g; GI=np.linalg.inv(G); sg=np.sqrt(np.linalg.det(g)); sq=al*sg
    U,F,Bt,FB,T=UF(Gam,G,GI,al,be,sg,pr,B); E=U[0]+abs(U[4]); sc=np.array([U[0]]+[E*np.sqrt(g[i,i]) for i in range(3)]+[E])
    note('conserved',np.max(np.abs(r[:5]-U)/sc),n)
    for a in range(3):
        big=np.max(np.abs(F[a])/np.array([U[0]/E]+[np.sqrt(g[i,i]) for i in range(3)]+[1]))
        note('flux',np.max(np.abs(r[5+7*a:10+7*a]-F[a])/np.array([U[0]/E]+[np.sqrt(g[i,i]) for i in range(3)]+[1]))/max(big,E*al*np.sqrt(GI[1+a,1+a]+be[a]**2/al**2)),n)
    # sources
    dG=np.zeros((4,4,4))
    def fill(dgk,dbk,dak):
        M=np.zeros((4,4)); b1=dgk@be+g@dbk; M[0,1:]=M[1:,0]=b1; M[1:,1:]=dgk; M[0,0]=-2*al*dak+be@dgk@be+2*be@g@dbk; return M
    for k in range(3): dG[1+k]=fill(dg[k],db[k],da[k])
    gt=-2*al*K+sum(be[k]*dg[k] for k in range(3))+np.einsum('kj,ik->ij',g,db)+np.einsum('ik,jk->ij',g,db); dG[0]=fill(gt,np.array([.3,-.7,.2]),0.9)
    mom=np.array([sq/2*np.sum(T*dG[1+j]) for j in range(3)])
    dal=np.concatenate([[0.9],da]); Gs=0.5*np.einsum('l,mlk->mk',GI[0],dG)+0.5*np.einsum('l,kml->mk',GI[0],dG)-0.5*np.einsum('l,lmk->mk',GI[0],dG)
    gn=np.zeros((4,4)); gn[:,0]=-dal; gn=gn+al*Gs; en=-sq*np.sum(T*gn)
    big=sq*np.max(np.abs(T))*np.max(np.abs(dG)); note('source momentum',np.max(np.abs(r[27:30]-mom))/big,n); note('source energy',abs(r[30]-en)/(big),n); note('source D',abs(r[26]),n)
    # stress-energy
    nu=np.concatenate([[1/al],-be/al]); Tl=G@T@G; Eu=nu@Tl@nu; Si=-(Tl@nu)[1:]; Sij=Tl[1:,1:]; tr=np.sum(np.linalg.inv(g)*Sij); s=r[31:42]
    note('stress-energy',max(abs(s[0]-Eu),np.max(np.abs(s[1:4]-Si)/np.sqrt(np.diag(g))),max(abs(s[4+q]-Sij[i,j])/np.sqrt(g[i,i]*g[j,j]) for q,(i,j) in enumerate(P)),abs(s[10]-tr))/Eu,n)
    # exact speeds: eigenvalues of dF/dw - lambda dU/dw, complex step, direction a, B^a fixed
    a=n%3; oth=[i for i in range(3) if i!=a]; x0=np.concatenate([pr,B[oth]]); hs=1e-30; J0=np.zeros((7,7)); J1=np.zeros((7,7))
    for k in range(7):
        x=x0.astype(complex); sk=max(abs(x0[k]),1e-300) if k in(0,4) else 1.0; x[k]+=1j*hs*sk; Bc=B.astype(complex); Bc[oth]=x[5:]
        Uc,Fc,Bc0,FBc,_=UF(Gam,G,GI,al,be,sg,x[:5],Bc); J0[:,k]=np.concatenate([Uc.imag,Bc0[oth].imag])/hs; J1[:,k]=np.concatenate([Fc[a].imag,FBc[a][oth].imag])/hs
    rs=1/np.max(np.abs(J0),axis=1); J0*=rs[:,None]; J1*=rs[:,None]; cs=1/np.max(np.abs(J0),axis=0); J0*=cs; J1*=cs
    ev=np.linalg.eigvals(np.linalg.solve(J0,J1)); 
    if np.max(np.abs(ev.imag))>1e-3*al: w['eig skipped']=(w.get('eig skipped',(0,0))[0]+1,n); continue
    lm,lp=r[5+7*a+5],r[5+7*a+6]; ll=al*np.sqrt(GI[1+a,1+a]+be[a]**2/al**2); lo,hi=-be[a]-ll,-be[a]+ll
    low.append((min(lp-ev.real.max(),ev.real.min()-lm)/ll,n)); over.append(max(lp-ev.real.max(),ev.real.min()-lm)/ll); note('beyond light',max(lp-hi,lo-lm)/ll,n)
for k,v in w.items(): print(f'{k:18s} {v[0]:.2e} case {v[1]}')
low.sort(); print('speeds: smallest margin (code outside exact, in light speeds)',[f'{a:.1e} (case {n})' for a,n in low[:4]],'largest excess %.3f median %.4f'%(max(over),np.median(over)),'cases',len(low))
