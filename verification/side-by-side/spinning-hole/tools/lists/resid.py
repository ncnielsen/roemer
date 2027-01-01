"""Roemer's rate of Q and its constraint on the exact hole (zero in the continuum), by radius and next to a box face filled from the parent. For ../../LISTS.md."""
import numpy as np
rng=np.random.default_rng(1)
a=np.array([.1,.2,.3]); A2=a@a; eta=np.diag([-1.,1,1,1])
def met(x):
    b=(x*x).sum(-1)-A2; ax=x@a
    r2=.5*b+np.sqrt(.25*b*b+ax*ax); r=np.sqrt(r2); H=r*r2/(r2*r2+ax*ax)
    l=np.ones(x.shape[:-1]+(4,)); l[...,1:]=(r[...,None]*x-np.cross(a,x)+(ax/r)[...,None]*a)/(r2+A2)[...,None]
    return eta+2*(H[...,None]*l)[...,:,None]*l[...,None,:]
E3=np.eye(3)
c6=[(-3,-1/60),(-2,9/60),(-1,-45/60),(1,45/60),(2,-9/60),(3,1/60)]
c4=[(-2,1/12),(-1,-8/12),(1,8/12),(2,-1/12)]; s4=[(-2,-1/12),(-1,16/12),(0,-30/12),(1,16/12),(2,-1/12)]
def d1(f,x,h,c): return np.stack([sum(w*f(x+k*h*E3[i]) for k,w in c)/h for i in range(3)],1)
def Hs(x):
    g=met(x); gi=np.linalg.inv(g); dg=np.zeros((len(x),4,4,4)); dg[:,1:]=d1(met,x,1e-2,c6)
    return -(np.einsum('nbc,nbac->na',gi,dg)-.5*np.einsum('nbc,nabc->na',gi,dg))
def rhs(x,h,f=met,fh=Hs,c=c4,s=s4):
    n=len(x); g=f(x); gi=np.linalg.inv(g); dg=np.zeros((n,4,4,4)); dg[:,1:]=d1(f,x,h,c)
    dd=np.zeros((n,3,3,4,4))
    for i in range(3):
        dd[:,i,i]=sum(w*f(x+k*h*E3[i]) for k,w in s)/h**2
        for j in range(i):
            dd[:,i,j]=sum(w*v*f(x+k*h*E3[i]+m*h*E3[j]) for k,w in c for m,v in c)/h**2; dd[:,j,i]=dd[:,i,j]
    H=fh(x); dH=np.zeros((n,4,4)); dH[:,1:]=d1(fh,x,h,c)
    G=.5*(np.einsum('nacb->ncab',dg)+np.einsum('nbca->ncab',dg)-dg)
    C=H+np.einsum('nab,ncab->nc',gi,G)
    Gu=np.einsum('ncd,ndab->ncab',gi,G)
    S=-(dH+dH.transpose(0,2,1))+2*np.einsum('ncab,nc->nab',Gu,H)
    S+=2*np.einsum('ncd,nef,neca,nfdb->nab',gi,gi,dg,dg)-2*np.einsum('ncd,nef,nace,nbdf->nab',gi,gi,G,G)
    al=1/np.sqrt(-gi[:,0,0]); tu=-gi[:,0]*al[:,None]; td=np.zeros((n,4)); td[:,0]=-al
    S+=(td[:,:,None]*C[:,None]+C[:,:,None]*td[:,None]-g*np.einsum('na,na->n',tu,C)[:,None,None])
    S-=np.einsum('nij,nijab->nab',gi[:,1:,1:],dd)
    return -(al**2)[:,None,None]*S,C,al
nrm=lambda v:np.sqrt((v.reshape(len(v),-1)**2).sum(1).mean())
def pts(r0,r1,n=300):
    u=rng.normal(size=(n,3)); u/=np.linalg.norm(u,axis=1)[:,None]; return u*rng.uniform(r0,r1,n)[:,None]
print("check, fine difference:",[float(nrm(v)) for v in rhs(pts(1.5,4),.01)[:2]])
for h in(.2,4/30,.1):
    o=[]
    for (r0,r1,l) in((1.7,2.1,0),(2.1,4,0),(4.2,8,1),(8.4,16,2),(16,32,3)):
        R,C,_=rhs(pts(r0,r1),h*2**l); o.append(f"{r0}-{r1}: {nrm(R):.1e} {nrm(C):.1e}")
    print(f"h={h:.3f} dtQ, C ",' | '.join(o))
# beside a face: box half width 4,8,16; the three outermost planes interpolated from the parent
def lag(s): # weights at fraction s of nodes -1,0,1,2
    return np.array([-s*(s-1)*(s-2)/6,(s+1)*(s-1)*(s-2)/2,-(s+1)*s*(s-2)/2,(s+1)*s*(s-1)/6])
def interp(f,x,H):
    i=np.floor(x/H+1e-9); fr=x/H-i; out=0
    wx,wy,wz=(lag(fr[:,q]) for q in range(3))
    for p in range(4):
        for q in range(4):
            for r in range(4):
                v=f((i+np.array([p-1,q-1,r-1]))*H); w=wx[p]*wy[q]*wz[r]; out=out+v*w.reshape((-1,)+(1,)*(v.ndim-1))
    return out
for h in(.2,4/30,.1):
    n=round(4/h)
    for l in(0,1,2):
        hh=h*2**l; face=4*2**l
        def band(f): return lambda x: np.where((np.abs(x).max(1)>face-2.5*hh).reshape((-1,)+(1,)*(f(x).ndim-1)),interp(f,x,2*hh),f(x))
        for k in(3,4):
            m=rng.integers(-(n-6),n-5,size=(200,3)); m[:,0]=n-k; x=m*hh*1.0
            R,C,_=rhs(x,hh,band(met),band(Hs)); R0,C0,_=rhs(x,hh)
            print(f"h={hh:.3f} face {face}: plane {k}: dtQ {nrm(R):.1e} (without interpolation {nrm(R0):.1e}), C {nrm(C):.1e} ({nrm(C0):.1e})")
