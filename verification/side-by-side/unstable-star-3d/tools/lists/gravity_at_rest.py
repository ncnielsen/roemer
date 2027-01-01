import io,contextlib
with contextlib.redirect_stdout(io.StringIO()): import gas_at_rest as o
import numpy as np
from scipy.interpolate import CubicSpline
# exact rest mass
rho=np.sqrt(np.maximum(o.p,0)/100); rr=np.linspace(0,o.Rs,200001); f=CubicSpline(o.x,np.r_[rho[::-1],rho])(rr)*o.sg(rr)**1.5*4*np.pi*rr**2
mb=np.trapezoid(f,rr); print('rest mass exact %.7f; o020 %.7f rel %+.2e'%(mb,2*.76770273706,2*.76770273706/mb-1))
def lap(u,h,order):
    s=0
    for ax in range(3):
        R=o.roll
        s=s+((-R(u,2,ax)+16*R(u,1,ax)-30*u+16*R(u,-1,ax)-R(u,-2,ax))/12 if order==4 else (2*(R(u,3,ax)+R(u,-3,ax))-27*(R(u,2,ax)+R(u,-2,ax))+270*(R(u,1,ax)+R(u,-1,ax))-490*u)/180)/h/h
    return s
for h in(.25,.2,.16):
  n=int(np.ceil(6/h));N=2*n
  for who in('other','Roemer','Roemer source in place','4th order, cells'):
    cells=who in('other','4th order, cells'); c=(np.arange(N)-n+(.5 if cells else 0))*h
    X=np.meshgrid(c,c,c,indexing='ij'); q=np.sqrt(sum(a*a for a in X)); a,g=o.metric(*X); chi=1/g
    d,od=(o.d6,6) if who=='other' else (o.d4,4)
    def gs(Y): return o.gas(*Y)
    if who=='Roemer':
        cc=(np.arange(N)-n+.5)*h; r,p=gs(np.meshgrid(cc,cc,cc,indexing='ij'))
        for ax in range(3): r,p=.5*(r+np.roll(r,1,ax)),.5*(p+np.roll(p,1,ax))
    else: r,p=gs(X)
    E=r+p; S=3*p
    ga=[d(a,i,h) for i in range(3)]; gc=[d(chi,i,h) for i in range(3)]
    D2=chi*(lap(a,h,od)-.5*sum(x*y for x,y in zip(ga,gc))/chi)
    Rs=2*lap(chi,h,od)-2.5*sum(x*x for x in gc)/chi
    k=-D2+4*np.pi*a*(E+S); th=.5*a*(Rs-16*np.pi*E); kn=4*np.pi*a*(E+S); tn=8*np.pi*a*E
    w=g**1.5; reg=[(0,1),(1,2),(2,3),(3,3.8),(3.8,4.8)]
    f=lambda u,v:' '.join('%+.1e'%((u*w)[(q>=x)&(q<y)].sum()/(v*w)[(q>=x)&(q<y)].sum()) for x,y in reg)
    i=(q<h); m=q<4.8
    print(h,'%-24s'%who,'K^ rate/source',f(k,kn),'| all %+.1e'%((k*w)[m].sum()/(kn*w)[m].sum()),'centre %+.1e'%(k[i].mean()/kn[i].mean()),'| Theta',f(th,tn),'all %+.1e'%((th*w)[m].sum()/(tn*w)[m].sum()))
