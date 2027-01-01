"""The edge of the specification on a cube of flat space, linearised, as one sparse matrix: the fastest growing modes, and where they live.
Written apart from the Rust code. python3 cube.py POINTS "OPTIONS" ...; options of change() and build(), e.g. "wave='metric'", "normal='face'", "layers=3"."""
import numpy as np, sys, scipy.sparse as sp, scipy.sparse.linalg as sl
def stencils(n,h):
    D1=np.zeros((n,n));D2=np.zeros((n,n));D3=np.zeros((n-3,n))
    for i in range(n):
        l,r=i,n-1-i
        if l>=2 and r>=2:
            a=[-2,-1,1,2],[1,-8,8,-1];b=[-2,-1,0,1,2],[-1,16,-30,16,-1];s=1
        elif min(l,r)==1:
            a=[-1,0,1,2,3],[-3,-10,18,-6,1];b=[-1,0,1,2,3,4],[10,-15,-4,14,-6,1];s=1 if l==1 else -1
        else:
            a=[0,1,2,3,4],[-25,48,-36,16,-3];b=[0,1,2,3,4,5],[45,-154,214,-156,61,-10];s=1 if l==0 else -1
        for o,w in zip(*a): D1[i,i+s*o]+=s*w/(12*h)
        for o,w in zip(*b): D2[i,i+s*o]+=w/(12*h*h)
    for j in range(n-3): D3[j,j:j+4]=[-1,3,-3,1]
    return D1,D2,-D3.T@D3
e=np.einsum; eta=np.diag([-1.,1,1,1]); PAIRS=[(0,0),(0,1),(0,2),(0,3),(1,1),(1,2),(1,3),(2,2),(2,3),(3,3)]
SYM=np.zeros((4,4),int)
for k,(a,b) in enumerate(PAIRS): SYM[a,b]=SYM[b,a]=k
def change(n,r,dd,d1,p,g0=0.,wave='weyl',gauge=True,cons=True,tt=True,c=(4,2)):
    """flat space; n (N,3) normal, r (N), dd (N,4,4,4,4), d1 (N,4,4,4), p (N,4,4)"""
    N=len(r); nn=np.zeros((N,4)); nn[:,1:]=n; t=np.zeros((N,4)); t[:,0]=1
    d,m=t+nn,t-nn; low=lambda v:v@eta; dl,ml,tl,nl=map(low,(d,m,t,nn))
    P=eta+e('na,nb->nab',tl,tl)-e('na,nb->nab',nl,nl); mix=e('ac,ncb->nab',eta,P); Pu=e('nab,bc->nac',mix,eta)
    Gam=.5*(e('nbac->nabc',d1)+e('ncab->nabc',d1)-d1)
    C=e('bc,nabc->na',eta,Gam); dG=.5*(e('ncbae->ncabe',dd)+e('nceab->ncabe',dd)-dd); dC=e('be,ncabe->nca',eta,dG)
    K=e('nc,nca->na',d,dC)+C/r[:,None]+.5*g0*(C-tl*e('na,na->n',d,C)[:,None])
    G=-(e('nc,ne,nceab->nab',d,d,dd)+(c[0]/r)[:,None,None]*e('nc,ncab->nab',d,d1)+(c[1]/r**2)[:,None,None]*p)
    R=.5*(e('ncbae->nacbe',dd)+e('naecb->nacbe',dd)-e('nabce->nacbe',dd)-e('nceab->nacbe',dd)); U=e('nacbe,nc,ne->nab',R,d,d)
    TT=lambda S:(lambda b:b-.5*P*e('nab,nab->n',Pu,b)[:,None,None])(e('nca,ncd,ndb->nab',mix,S,mix))
    W=2*TT(U) if wave=='weyl' else TT(G)
    if not gauge: G=G*0
    if not cons: K=K*0
    g=e('nab,nb->na',G,d); dot=lambda a,b:e('na,na->n',a,b)[:,None,None]; o=lambda a,b:e('na,nb->nab',a,b); s2=lambda a:a+a.transpose(0,2,1)
    gP,KP=e('nca,nc->na',mix,g),e('nca,nc->na',mix,K)
    D=.25*(dot(g,d)*o(ml,ml)+dot(g,m)*s2(o(ml,dl))+2*dot(K,m)*o(dl,dl))-.5*s2(o(ml,gP))-s2(o(dl,KP))+P*dot(K,d)
    return D+(W if tt else 0)
def build(n,sig=.1,normal='radial',layers=1,**kw):
    h=2/(n-1);x=np.linspace(-1,1,n);D1,D2,KO=map(sp.csr_matrix,stencils(n,h)); I=sp.identity(n)
    k3=lambda *q:sp.kron(sp.kron(q[0],q[1]),q[2]).tocsr()
    on=lambda a,M:k3(*[M if b==a else I for b in range(3)])
    F=[on(a,D1) for a in range(3)]; S={}
    for a in range(3):
        for b in range(a,3): S[a,b]=S[b,a]=on(a,D2) if a==b else (F[a]@F[b])
    Lap=S[0,0]+S[1,1]+S[2,2]; KK=sum(on(a,KO) for a in range(3))*sig/(64*h)
    X=np.stack([g.ravel() for g in np.meshgrid(x,x,x,indexing='ij')],1); N=n**3
    idx=np.where(np.abs(X).max(1)>1-h*(layers-.5))[0]; Xe=X[idx]; r=np.sqrt((Xe**2).sum(1))
    if normal=='radial': nn=Xe/r[:,None]
    else:
        nn=np.where(np.abs(np.abs(Xe)-1)<1e-9,np.sign(Xe),0.); nn/=np.sqrt((nn**2).sum(1))[:,None]
    M=len(idx); R=sp.csr_matrix((np.ones(M),(np.arange(M),idx)),(M,N)); E=sp.identity(N).tocsr()
    A11=sp.kron(sp.identity(10),KK); A12=sp.identity(10*N); A21=sp.kron(sp.identity(10),Lap).tolil(); A22=sp.kron(sp.identity(10),KK)
    A21=A21.tocsr();
    add21,add22=[],[]
    Z=lambda *s:np.zeros((M,)+s)
    for kp,(a,b) in enumerate(PAIRS):
        for c in range(4):
            for f in range(c,4):
                dd=Z(4,4,4,4)
                for i,j in {(c,f),(f,c)}:
                    for u,v in {(a,b),(b,a)}: dd[:,i,j,u,v]=1
                y=change(nn,r,dd,Z(4,4,4),Z(4,4),**kw)
                if c==0 and f==0: Op,dst=Lap,add21
                elif c==0: Op,dst=F[f-1],add22
                else: Op,dst=S[c-1,f-1],add21
                for k,(u,v) in enumerate(PAIRS):
                    co=.5*y[:,u,v]
                    if np.abs(co).max()>1e-14: dst.append((k,kp,R.T@(sp.diags(co)@(R@Op))))
        for c in range(4):
            d1=Z(4,4,4)
            for u,v in {(a,b),(b,a)}: d1[:,c,u,v]=1
            y=change(nn,r,Z(4,4,4,4),d1,Z(4,4),**kw)
            for k,(u,v) in enumerate(PAIRS):
                co=.5*y[:,u,v]
                if np.abs(co).max()>1e-14: (add22 if c==0 else add21).append((k,kp,R.T@(sp.diags(co)@(R@(E if c==0 else F[c-1])))))
        p=Z(4,4)
        for u,v in {(a,b),(b,a)}: p[:,u,v]=1
        y=change(nn,r,Z(4,4,4,4),Z(4,4,4),p,**kw)
        for k,(u,v) in enumerate(PAIRS):
            co=.5*y[:,u,v]
            if np.abs(co).max()>1e-14: add21.append((k,kp,R.T@(sp.diags(co)@R)))
    def total(l):
        B=[[None]*10 for _ in range(10)]
        for k,kp,Mx in l: B[k][kp]=Mx if B[k][kp] is None else B[k][kp]+Mx
        for k in range(10):
            if B[k][k] is None: B[k][k]=sp.csr_matrix((N,N))
        return sp.bmat(B).tocsr()
    A=sp.bmat([[A11,A12],[A21+total(add21),A22+total(add22)]]).tocsr()
    return A,X,h
def leading(A,h,k=4,T=2.,tol=1e-4):
    dt=.25*h; m=round(T/dt); 
    def prop(v):
        for _ in range(m):
            a=A@v; b=A@a; c=A@b; d=A@c; v=v+dt*a+dt**2/2*b+dt**3/6*c+dt**4/24*d
        return v
    w,v=sl.eigs(sl.LinearOperator(A.shape,prop,dtype=float),k=k,ncv=24,tol=tol,v0=np.random.default_rng(1).normal(size=A.shape[0]))
    i=np.argsort(-abs(w)); return np.log(abs(w[i]))/(m*dt),v[:,i]
if __name__ == "__main__":
    n = int(sys.argv[1])
    for a in sys.argv[2:]:
        A,X,h=build(n,**eval('dict(%s)'%a)); w,v=leading(A,h,k=2,tol=1e-3); print(n,a,np.round(w,4))
        p=(abs(v[:10*n**3,0])**2).reshape(10,-1); on=(np.abs(np.abs(X)-1)<1e-9).sum(1)
        print('rms by number of faces a point lies on (0..3):',[float('%.2e'%np.sqrt(p[:,on==k].sum(0).mean())) for k in range(4)],'components',np.round(np.sqrt(p.sum(1)/p.sum()),2),flush=True)
