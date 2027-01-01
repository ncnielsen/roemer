"""The outgoing condition of second order on one scalar field in the cube, by symmetry: python3 cube_scalar.py POINTS ..."""
import numpy as np, sys
from cube import stencils
def half(n,odd):
    m=n//2
    k=np.arange(1 if odd else 0,m+1); S=np.zeros((n,len(k)))
    for c,i in enumerate(k):
        S[m+i,c]=1; S[m-i,c]+= -1 if odd else (1 if i else 0)
    R=np.zeros((len(k),n)); R[np.arange(len(k)),m+k]=1
    return S,R
def rates(n,par,sig=.1,order=2,layers=1,c=(4,2)):
    h=2/(n-1);x=np.linspace(-1,1,n);D1,D2,K=stencils(n,h)
    o=[];
    for p in par:
        S,R=half(n,p); xx=R@x
        o.append((R@D2@S, R@(x[:,None]*D1)@S, R@K@S, xx))
    def k3(a,b,c): return np.kron(np.kron(a,b),c)
    I=[np.eye(len(q[3])) for q in o]
    def on(t): return k3(*[t.get(a,I[a]) for a in range(3)])
    Lap=sum(on({a:o[a][0]}) for a in range(3)); KK=sum(on({a:o[a][2]}) for a in range(3))*sig/(64*h)
    X=np.stack([g.ravel() for g in np.meshgrid(*[q[3] for q in o],indexing='ij')]); r=np.sqrt((X**2).sum(0)+1e-300)
    N=len(r); xd=sum(on({a:o[a][1]}) for a in range(3))
    dd=sum((X[a]**2)[:,None]*on({a:o[a][0]}) for a in range(3))+sum(2*on({a:o[a][1],b:o[b][1]}) for a,b in((0,1),(0,2),(1,2)))
    edge=(np.abs(X).max(0)>1-h*(layers-.5)).astype(float)[:,None]
    nd=xd/r[:,None]; dd=dd/(r**2)[:,None]; ir=1/r
    E=np.eye(N)
    # dd u total= X + 2 n.dQ + nn u
    QU=Lap-edge*.5*(Lap+dd+c[0]*ir[:,None]*nd+c[1]*(ir**2)[:,None]*E)
    QQ=-edge*.5*(2*nd+c[0]*ir[:,None]*E)
    A=np.block([[KK,E],[QU,QQ+KK]])
    w,v=np.linalg.eig(A); i=np.argmax(w.real); return w[np.argsort(-w.real)[:3]],X,v[:N,i]
if __name__=="__main__":
    for n in map(int,sys.argv[1:]):
        for par in((0,0,0),(1,0,0),(1,1,0),(1,1,1)):
            w,_,_=rates(n,par); print(n,par,np.round(w,4),flush=True)
