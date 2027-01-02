"""The fastest growing mode of the edge of section 4 on 11 points: size of its parts at faces, edges and corners. d, m: along d^a, m^a; A: on the surface."""
from corner import *
n = 11; A, X, h = build(n, 'old'); par, S, R = list(classes(n))[3]; lam, res, v, _ = arnoldi((R@A@S).tocsr(), h, k=4)
z = S@v[:, 0]; lam = lam[0]; N = n**3; print('eigenvalue', np.round(lam, 5), 'residual %.0e' % res[0])
eta = flat(np.zeros(3))[0]; D1, D2, _ = stencils(n, h); psi=z[:10*N].reshape(10,n,n,n); Q=z[10*N:].reshape(10,n,n,n)
full4=lambda p:np.stack([np.stack([p[SYM[a,b]] for b in range(4)]) for a in range(4)])
d=lambda u,a:np.moveaxis(np.tensordot(D1,u,(1,a+u.ndim-3)),0,a+u.ndim-3)
d2=lambda u,a:np.moveaxis(np.tensordot(D2,u,(1,a+u.ndim-3)),0,a+u.ndim-3)
g,q=full4(psi),full4(Q)
d1=np.stack([q]+[d(g,a) for a in range(3)])
dd=np.zeros((4,4)+g.shape,complex); dd[0,0]=lam*q
for i in range(3):
    dd[0,i+1]=dd[i+1,0]=d(q,i)
    for j in range(3): dd[i+1,j+1]=d2(g,i) if i==j else d(d(g,max(i,j)),min(i,j))
C=e('bc,bac...->a...',eta,d1)-.5*e('bc,abc...->a...',eta,d1)
R=.5*(e('bcad...->abcd...',dd)+e('adbc...->abcd...',dd)-e('acbd...->abcd...',dd)-e('bdac...->abcd...',dd))
ax=np.abs(X).reshape(n,n,n,3); on=(ax>1-1e-9).sum(-1); inner=(ax.max(-1)<1-.5*h-h)
rms=lambda T,m:np.sqrt((np.abs(T.reshape(-1,n,n,n))**2).sum(0)[m].mean())
for what,m in [('inside',inner)]+[(k,on==i) for i,k in enumerate(['not on a face','face','edge','corner'])]:
    print('%-14s metric %.2e  first derivatives %.2e  C %.2e  second derivatives %.2e  curvature %.2e'%(what,rms(g,m),rms(d1,m),rms(C,m),rms(dd,m),rms(R,m)))
# the corner: components along d, m, surface
r=np.sqrt((X**2).sum(1)); nn=np.concatenate([np.zeros((N,1)),X/np.maximum(r,1e-9)[:,None]],1); t=np.zeros((N,4)); t[:,0]=1
dv,mv=t+nn,t-nn; G=g.reshape(4,4,N).transpose(2,0,1)
P=np.eye(4)[None]+0; P=np.broadcast_to(np.diag([0.,1,1,1]),(N,4,4))-e('na,nb->nab',nn,nn)
c=lambda a,b:e('nab,na,nb->n',G,a,b); s=lambda a:e('nab,na,nbc->nc',G,a,P)
S=e('nab,nac,nbd->ncd',G,P,P); tr=e('naa->n',S); TTp=S-.5*P*tr[:,None,None]
fl=on.ravel()
for what,i in [('face',1),('edge',2),('corner',3)]:
    w=fl==i; a=lambda v:np.sqrt((np.abs(v.reshape(N,-1))**2).sum(1)[w].mean())
    print(what,'dd %.1e dm %.1e mm %.1e dA %.1e mA %.1e trace %.1e TT %.1e'%tuple(map(a,(c(dv,dv),c(dv,mv),c(mv,mv),s(dv),s(mv),tr,TTp))))
