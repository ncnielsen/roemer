# scalar field outside the hole from the plane z = 0 (the head-on is axisymmetric about x): integral of |phi|^2 sqrt(gamma) over coordinate shells
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../../tools'))
from render_fields import read_xdmf
import numpy as np
edges=[2,5,10,20,40,80,160,250]
print('t   shells',edges,' total r>2')
for t,bl in read_xdmf(sys.argv[1]):
    if t%20 and t not in (0,110,112,115,118,125): continue
    S=np.zeros(len(edges)-1); done=[]
    for b in sorted(bl,key=lambda b:-b.level):
        p=b.plane('abs_phi')[0]; c=b.plane('chi')[0]; ny,nx=p.shape
        x=b.origin[0]+b.dx*np.arange(nx); y=b.origin[1]+b.dx*np.arange(ny); X,Y=np.meshgrid(x,y)
        ok=np.ones_like(p,bool)
        for (x0,x1,y0,y1) in done: ok&=~((X>=x0)&(X<=x1)&(Y>=y0)&(Y<=y1))
        f=np.where(ok,p**2*c**-1.5*np.pi*np.abs(Y)*b.dx**2,0)   # both half planes: pi |y| each
        R=np.hypot(X,Y); S+=np.array([f[(R>=a)&(R<e)].sum() for a,e in zip(edges,edges[1:])])
        done.append((x[0],x[-1],y[0],y[-1]))
    print(f"{t:4.0f} "+' '.join(f"{s:.2e}" for s in S)+f"  {S.sum():.3e}")
