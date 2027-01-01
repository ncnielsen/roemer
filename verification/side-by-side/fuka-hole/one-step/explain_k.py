"""ONE_STEP.md, section 13: is what is left of the Toolkit's rates of K and A the form of one term? explain_k.py STATE RATES,
RATES: the third calculation's rates in phi with --inverse undivided. Order 0: axes as stored; order 2: turned round, a control that must fail."""
import sys
from judge import *
import numpy as np
S=sys.argv[1]; _,st=read_common(S+"/common.h5",earlier=False); B=Boxes(st); L=B.L
ix0=outputs(S+"/t/rates"); it0=min(x[1] for x in ix0)
C={"undivided":Terms(sys.argv[2])}
def d1(f,ax,h):
    r=np.full(f.shape,np.nan); s=lambda a,b:tuple(slice(a,b) if i==ax else slice(None) for i in range(3)); n=f.shape[ax]
    r[s(2,n-2)]=(f[s(0,n-4)]-8*f[s(1,n-3)]+8*f[s(3,n-1)]-f[s(4,n)])/(12*h); return r
for k in (1,2,4,6,8):
    m=B.m[k]; F=st[k]["fields"]; h=st[k].get("h") or st[k].get("spacing"); r=theirs(ix0,it0,k,rates=True)[0]; U=C["undivided"]
    X,Y,Z=(0,1,2)
    g={n:F[n] for n in ("gxx","gxy","gxz","gyy","gyz","gzz")}; a=F["alpha"]
    c=dict(xx=g["gyy"]*g["gzz"]-g["gyz"]**2,xy=g["gxz"]*g["gyz"]-g["gxy"]*g["gzz"],xz=g["gxy"]*g["gyz"]-g["gxz"]*g["gyy"],yy=g["gxx"]*g["gzz"]-g["gxz"]**2,yz=g["gxy"]*g["gxz"]-g["gxx"]*g["gyz"],zz=g["gxx"]*g["gyy"]-g["gxy"]**2)
    d=g["gxx"]*c["xx"]+g["gxy"]*c["xy"]+g["gxz"]*c["xz"]
    phi=F["phi"] if "phi" in F else -np.log(F["chi"])/4
    for order in ((0,1,2),(2,1,0)):
        da=[d1(a,x,h) for x in order]; dp=[d1(phi,x,h) for x in order]; ij=[["xx","xy","xz"],["xy","yy","yz"],["xz","yz","zz"]]
        cr=sum(c[ij[i][j]]*dp[i]*da[j] for i in range(3) for j in range(3)); e4=np.exp(-4*phi)
        for n,co in (("trK",6*e4*(d-1)*cr),("Axx",-2*e4*(d-1)*cr*g["gxx"]),("Axy",-2*e4*(d-1)*cr*g["gxy"]),("Azz",-2*e4*(d-1)*cr*g["gzz"])):
            for reg,mask in B.reg[k].items():
                if reg not in ("inside","near the join","overwritten"): continue
                q=mask&(B.b[k]["far"]<=B.E); w=U("all",k,n,m); q&=np.isfinite(w)
                if not q.any(): continue
                e=(crop(r[n],m)-w)[q]; z=crop(co,m)[q]; 
                if reg=="inside" or order[0]==0: print(k,order[0],n,reg,"allowed %.1e before %.2e after %.2e largest %.2e"%(B.allowed(k,n),rms(e),rms(e-z),abs(e-z).max()))
