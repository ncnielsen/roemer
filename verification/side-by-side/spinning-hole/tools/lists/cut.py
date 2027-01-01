"""The points that simple excision copies in check 5 (sphere 1.5M, reach 3): number, place, direction. For ../../LISTS.md."""
import numpy as np
a=np.array([.1,.2,.3]); A2=a@a
def kerr(x):
    b=(x*x).sum(-1)-A2; ax=x@a
    r2=.5*b+np.sqrt(.25*b*b+ax*ax); r=np.sqrt(r2); H=r*r2/(r2*r2+ax*ax)
    l=(r[...,None]*x-np.cross(a,x)+(ax/r)[...,None]*a)/(r2+A2)[...,None]
    return r,H,l
rp=1+np.sqrt(1-A2); print("r+",rp,"to",np.sqrt(rp**2+A2))
for h in(.2,4/30,.1):
  for lev in(0,1,2):
    hh=h*2**lev
    m=int(4.5/hh)+1; g=np.arange(-m,m+1)*hh
    X=np.stack(np.meshgrid(g,g,g,indexing="ij"),-1); n=len(g)
    act=(X**2).sum(-1)>=1.5**2
    idx=np.argwhere(act&((X**2).sum(-1)<3.9**2)) if hh<.5 else np.argwhere(act&((X**2).sum(-1)<4**2))
    def cnt(p,ax,d):
        c=0
        for k in(1,2,3):
            q=p.copy(); q[ax]+=d*k
            if not(0<=q[ax]<n): return 3
            if not act[tuple(q)]: break
            c+=1
        return c
    full={}
    def s_of(p):
        s=[]
        for ax in range(3):
            l,r=cnt(p,ax,-1),cnt(p,ax,1); s.append(1 if l<3 else -1 if r<3 else 0)
        return np.array(s)
    cp=[]
    for p in idx:
        s=s_of(p)
        if s.any():
            for k in range(1,5):
                q=p+k*s
                if not s_of(q).any(): break
            else: k=99
            cp.append((p,s,k))
    P=np.array([X[tuple(p)] for p,_,_ in cp]); S=np.array([s for _,s,_ in cp]); K=np.array([k for *_,k in cp])
    u=S/np.linalg.norm(S,axis=1)[:,None]; r,H,l=kerr(P)
    Xs=P+K[:,None]*S*hh; rs,Hs,ls=kerr(Xs)
    one=2*H*(l*u).sum(1)**2>1; ones=2*Hs*(ls*u).sum(1)**2>1
    d=K*np.linalg.norm(S,axis=1)*hh
    print(f"h={hh:.3f} copied {len(P)} ; Kerr r max {r.max():.3f}; outside horizon {np.mean(r>rp):.1%} ; source outside {np.mean(rs>rp):.1%}, source r max {rs.max():.2f}; copy distance mean {d.mean():.2f} max {d.max():.2f}; two-way along copy dir: at point {1-one.mean():.1%}, at source {1-ones.mean():.1%}; worst k {K.max()}")
print("--- null direction instead, finest level; and the error of a copied rate that falls as 1/r^2")
T=np.array([[i,j,k] for i in(-1,0,1) for j in(-1,0,1) for k in(-1,0,1) if (i,j,k)!=(0,0,0)]); U=T/np.linalg.norm(T,axis=1)[:,None]
for h in(.2,4/30,.1):
    m=int(3/h)+1; g=np.arange(-m,m+1)*h; X=np.stack(np.meshgrid(g,g,g,indexing="ij"),-1); R2=(X**2).sum(-1); act=R2>=2.25-1e-12
    def ok(q): return all(act[tuple(q+np.eye(3,dtype=int)[ax]*d*k)] for ax in range(3) for d in(-1,1) for k in(1,2,3))
    n1=n2=N=0; e=[]; sg=[]
    for p in np.argwhere(act&(R2<2.4**2)):
        if ok(p): continue
        N+=1; x=X[tuple(p)]; r,H,l=kerr(x[None]); c=U@l[0]; n1+=2*H[0]*c.max()**2<=1
        s=[]
        for ax in range(3):
            L=all(act[tuple(p-np.eye(3,dtype=int)[ax]*k)] for k in(1,2,3)); Rr=all(act[tuple(p+np.eye(3,dtype=int)[ax]*k)] for k in(1,2,3))
            s.append(1 if not L else -1 if not Rr else 0)
        s=np.array(s); k=next(k for k in range(1,5) if ok(p+k*s)); e.append(1-(R2[tuple(p)]/R2[tuple(p+k*s)]))
        cs=s@l[0]/np.linalg.norm(s); sg.append(np.degrees(np.arccos(min(1,cs))))
    print(f"h={h:.3f}: {N} copied; two-way along the nearest grid direction to the null one {n1/N:.1%}; angle of the diagonal to the null direction mean {np.mean(sg):.0f} max {np.max(sg):.0f} deg; error of a copied 1/r^2 rate mean {np.mean(e):.0%} max {np.max(e):.0%}")
