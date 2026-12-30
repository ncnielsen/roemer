"""Makes results.csv, family_*.csv from the solver.  Needs proca.pkl s02.pkl s005.pkl."""
import csv, pickle, numpy as np
from scipy.interpolate import CubicSpline, make_interp_spline
from stars import *
def load(fn,eq): return [Star(eq,*t) for t in pickle.load(open(fn,"rb"))]
P=load("proca.pkl",Proca())
S2=load("s02.pkl",Scalar("solitonic",0.2/2**.5)); S5=load("s005.pkl",Scalar("solitonic",0.05))
rows=[]
def both(st,a,b): return solve(st,a,b,FINE),solve(st,a,b,COARSE)
def add(name,qs,f,c):
    """qs: (label, printed string, function)"""
    for lab,pr,fn in qs:
        vf,vc=fn(f),fn(c)
        if pr is None: d=e=""
        else:
            u=10.0**(-len(pr.split(".")[1])); d="%.3f"%((vf-float(pr))/u); e="%.1e"%abs((vf-vc)/u)
        rows.append([name,lab,pr or "","%.10g"%vf,"%.10g"%vc,d,e]); print(*rows[-1],sep="  ",flush=True)
M=lambda s:s.M; W=lambda s:s.w; Q=lambda s:s.Q()
Phi=lambda s:s.c; f0=lambda s:s.c*np.exp(s.L0)
g=4*PI
# --- step 1, 1307.4812
for nm,eq,cc,sc,pr in (
  ("1307 mini I",Scalar("mini"),0.1916,1/g**.5,("0.853087","0.63300","7.86149","0.54000","12.4194")),
  ("1307 massive I",Scalar("massive",lam=800*PI),0.094,1/(2*g)**.5,("0.82629992558783","2.25721","15.6565","1.86513","6.9362")),
  ("1307 massive II",Scalar("massive",lam=800*PI),0.155,1/(2*g)**.5,("0.79545061700675","1.92839","11.3739","1.53394","5.8981"))):
    st=start(eq); d=1 if st.c<cc*sc else -1
    st=follow(st,d,stop=lambda s:(s.c-cc*sc)*d>=0)[-1]
    f,c=both(st,[1,0,0],np.log(cc*sc))
    add(nm+" (phi_c=%g)"%cc,[("omega",pr[0],W),("M",pr[1],M),("R99",pr[2],lambda s:s.radius()),("M*omega",pr[3],lambda s:s.M*s.w),("R/M",pr[4],lambda s:s.radius()/s.M)],f,c)
    if "massive" in nm:    # rule of step 1: the star with the printed 14-digit omega
        w=float(pr[0]); f,c=both(st,[0,1,0],w)
        add(nm+" best star (omega as printed)",[("phi_c","0.094" if cc<.1 else "0.155",lambda s:s.c/sc),("omega",pr[0],W),("M",pr[1],M),("R99",pr[2],lambda s:s.radius()),("M*omega",pr[3],lambda s:s.M*s.w),("R/M",pr[4],lambda s:s.radius()/s.M)],f,c)
# --- solitonic
L5=(8*PI)**.5*.05
for nm,cc,pr in (("1307 solitonic I",1.05,("0.4868397897","1.847287","5.72982","0.89933","3.1017")),("1307 solitonic II",1.10,("0.4931624244","1.698627","5.08654","0.83770","2.9945"))):
    k=np.log(cc*.05/2**.5); r=crossings(S5,0,k)
    for i,st in enumerate(r):
        f,c=both(st,[1,0,0],k)
        last=i==len(r)-1
        p=pr if last else [None]*5
        add(nm+" (phi_c=%g, star %d of %d with this centre)"%(cc,i+1,len(r)),[("omega~",p[0],lambda s:s.w/L5),("M~",p[1],lambda s:s.M*L5),("R99~",p[2],lambda s:s.radius()*L5),("M*omega",p[3],lambda s:s.M*s.w),("R/M",p[4],lambda s:s.radius()/s.M)],f,c)
comp=lambda s:np.max(s.Y[2,1:]/np.concatenate([(s.x[:-1,None]+np.diff(s.x)[:,None]*(s.nodes()[1:]+1)/2).ravel()]))
for nm,a,p22,p21 in (("S-170",.17,("0.7134","0.4392","3.97","0.222"),("0.713","0.439","3.98","0.222")),("S-160",.16,("0.5368","0.5375","4.18","0.166"),None),("S-147",.147,("0.3606","0.6784","4.48","0.115"),None),("S-100",.1,("0.2701","0.8506","6.21","0.070"),None)):
    k=np.log(a/2**.5); r=crossings(S2,0,k)
    for i,st in enumerate(r):
        f,c=both(st,[1,0,0],k)
        for pp,t in ((p22,"2212"),(p21,"2108")):
            if pp: add("%s %s (star %d of %d with this centre)"%(t,nm,i+1,len(r)),[("M",pp[0],M),("omega",pp[1],W),("r99",pp[2],lambda s:s.radius()),("max m/r",pp[3],comp)],f,c)
# --- Proca at given omega
cp=lambda p:[("centre |n.A| (4piG=1)",p,Phi),("centre A_t (4piG=1)",p,f0),("centre |n.A| (G=1)",p,lambda s:s.c/g**.5),("centre A_t (G=1)",p,lambda s:f0(s)/g**.5)]
for nm,w,b,m,q,cen in (("1702 PS1",.95,1,"0.849","0.864","0.0214"),("1702 PS2",.90,1,"1.036","1.063","0.0779"),("1702 PS3",.85,1,"1.039","1.065","0.2121"),("1702 PS4",.85,2,"0.576","0.504","2.2547"),("1702 PS5",.90,2,"0.496","0.412","5.6473"),("1806 PS00",.98,1,"0.580","0.584","0.0046"),("1806 PS0",.97,1,"0.693","0.702","0.0087")):
    st=crossings(P,1,w)[b-1]; f,c=both(st,[0,1,0],w)
    add(nm+" (omega=%g, branch %d)"%(w,b),[("M",m,M),("Q",q,Q)]+cp(cen),f,c)
# --- ultra-compact Proca stars
lc=np.array([s.q()[0] for s in P]); assert np.all(np.diff(lc)>0)
tab={k:np.array([fn(s) for s in P]) for k,fn in (("w",W),("M",M),("Q",Q))}
lr=[s.light_rings() for s in P]
i0=max(i for i in range(len(P)) if len(lr[i])!=2)+1
xs=np.linspace(lc[0],lc[-1],400001)
sp_={k:make_interp_spline(lc,v,5)(xs) for k,v in tab.items()}
for j,k in ((0,"rm"),(1,"rp")):
    v=np.array([lr[i][j]/P[i].M for i in range(i0,len(P))])
    ys=np.full_like(xs,np.nan); ok=xs>=lc[i0]
    ys[ok]=np.exp(make_interp_spline(lc[i0:],np.log(v),5)(xs[ok])); sp_[k]=ys
print("light rings from centre",P[i0].c,"omega",P[i0].w,"M",P[i0].M)
imax=np.argmax(tab["M"]); cM=P[imax].c; print("maximum mass star: centre",cM,"w",P[imax].w,"M",P[imax].M,"; family ends at",P[-1].c,"= x",P[-1].c/cM)
def LR(j): return lambda s:s.light_rings()[j]/s.M if len(s.light_rings())==2 else np.nan
pr={"PS1":("0.8890","0.5666","0.4899","0.042","0.065"),"PS2":("0.8911","0.5621","0.4849","0.016","0.034"),"PS3":("0.8914","0.5636","0.4866","0.007","0.018")}
loc=[]
for nm,p in pr.items():
    for rule,ks in (("w,M,Q",("w","M","Q")),("w,M,Q,r-,r+",("w","M","Q","rm","rp"))):
        d=np.max([np.abs(sp_[k]-float(v))*10**len(v.split(".")[1]) for k,v in zip(("w","M","Q","rm","rp"),p) if k in ks],axis=0)
        d=np.where(np.isnan(d),1e9,d)
        ii=[i for i in range(1,len(d)-1) if d[i]<=d[i-1] and d[i]<d[i+1]]
        for i in sorted(ii,key=lambda i:d[i]):
            loc.append([nm,rule,"%.8g"%np.exp(xs[i]),"%.6g"%(np.exp(xs[i])/cM)]+["%.7f"%sp_[k][i] for k in ("w","M","Q","rm","rp")]+["%.3f"%d[i]])
            print("local best",*loc[-1])
        i=min(ii,key=lambda i:d[i])
        st=P[np.argmin(np.abs(lc-xs[i]))]
        f,c=both(st,[1,0,0],xs[i])
        add("1709 %s best by %s"%(nm,rule),[("omega",p[0],W),("M",p[1],M),("Q",p[2],Q),("r-/M",p[3],LR(0)),("r+/M",p[4],LR(1)),("centre |n.A| (4piG=1)",None,Phi),("centre A_t (4piG=1)",None,f0)],f,c)
wr=csv.writer(open("results.csv","w")); wr.writerow(["star","quantity","printed","value fine","value coarse","difference in printed units","fine-coarse in printed units"]); wr.writerows(rows)
wr=csv.writer(open("local_best_1709.csv","w")); wr.writerow("star rule centre_4piG centre/centre_maxmass omega M Q r-/M r+/M largest_difference".split()); wr.writerows(loc)
wr=csv.writer(open("family_proca.csv","w")); wr.writerow(["centre |n.A| (4piG=1)","centre A_t (4piG=1)","omega","M","Q","r99","r-","r+","central lapse"])
for s,l in zip(P,lr): wr.writerow(["%.12g"%v for v in (s.c,f0(s),s.w,s.M,s.Q(),s.radius())]+(["%.10g"%v for v in l] if len(l)==2 else ["",""])+["%.10g"%np.exp(s.L0)])
wr=csv.writer(open("family_solitonic.csv","w")); wr.writerow(["sigma_0","paper convention of sigma_0 and centre","centre","omega","M","Q","r99","central lapse","omega/(Lambda mu)","M*Lambda mu","r99*Lambda mu"])
for F,sg,cv,cf in ((S2,.2,"2108/2212 (A)",2**.5),(S5,.05,"1307 (tilde phi_c)",2**.5/.05)):
    L=(8*PI)**.5*F[0].eq.sigma
    for s in F:
        ex=["%.12g"%v for v in (s.w/L,s.M*L,s.radius()*L)] if sg==.05 else ["","",""]
        wr.writerow([sg,cv]+["%.12g"%v for v in (s.c*cf,s.w,s.M,s.Q(),s.radius(),np.exp(s.L0))]+ex)
# checks: first law dM = w dQ by splines in ln centre
for nm,F in (("proca",P),("s0.2",S2),("s0.05",S5)):
    t=np.concatenate([[0],np.cumsum([np.linalg.norm((b.q()-a.q())*WT) for a,b in zip(F[:-1],F[1:])])])
    m=make_interp_spline(t,[s.M for s in F],5).derivative()(t); q=make_interp_spline(t,[s.Q() for s in F],5).derivative()(t)
    r=np.abs(m-np.array([s.w for s in F])*q)[5:-5]; print("first law",nm,"median |dM-w dQ|/max|dM|",np.median(r)/np.abs(m).max(),"max",r.max()/np.abs(m).max())
