import h5py,numpy as np,glob,sys
sys.path.insert(0,"."); from judge import exact_metric,exact_slice
P=.0234375
bins=[(1.13,1.5),(1.5,2),(2,3),(3,6),(6,9),(9,12),(12,18),(18,24),(24,48),(48,96)]
def load(path,idx):
    f=h5py.File(sorted(glob.glob(path+"/*.h5"))[idx],"r"); R=[];E=[];t=f.attrs.get("time",None)
    L=[]
    for k in f:
        if k.startswith("level"):
            g=f[k]; o=g.attrs["origin_xyz"]; h=float(g.attrs["spacing"]); a=g["gt_xx"][0]; n=a.shape[-1]
            x=o[0]+h*np.arange(n); y=o[1]+h*np.arange(n); j=int(np.argmin(abs(y))); L.append((h,x,a[j],y[j]))
    L.sort(key=lambda q:q[0]); inner=0; info=[]
    for h,x,v,yj in L:
        r=np.sqrt((x-P)**2+2*P**2); q=np.array(exact_slice.exact(r)["q"]); e=v-exact_metric(q,(x-P)/r)
        s=np.convolve(e,[-1/16,4/16,10/16,4/16,-1/16],"same"); s[:3]=np.nan; s[-3:]=np.nan
        m=(x>0)&(x>inner)&(r>1.13)&np.isfinite(s); inner=x[-1]-3*h
        info.append((round(float(x[-1]),2),round(h,4))); R+=list(r[m]); E+=list(s[m])
    return np.array(R),np.array(E),info
runs={"low":"runs/low_fields","repeat":"search/repeat_fields","half-step":"search/half-step_fields","larger":"search/larger-boxes_fields"}
for idx in (1,-1):
    print("output",idx,"  rms of the smooth error, 1e-6, by radius")
    print("%-10s"%"", " ".join("%9s"%("%g-%g"%b) for b in bins),"  max(1e-6) at, of 1.13-60")
    D={}
    for n,p in runs.items():
        R,E,info=load(p,idx); D[n]=(R,E)
        q=[1e6*np.sqrt(np.mean(E[(R>=a)&(R<b)]**2)) if ((R>=a)&(R<b)).any() else np.nan for a,b in bins]
        m=R<60; i=abs(E[m]).argmax(); big=[(round(float(R[k]),2),round(float(1e6*E[k]),1)) for k in range(1,len(E)-1) if R[k]<60 and abs(E[k])>abs(E[k-1]) and abs(E[k])>=abs(E[k+1]) and abs(E[k])>4e-6]
        print("%-10s"%n," ".join("%9.2f"%x for x in q),"  %.1f at %.2f"%(1e6*abs(E[m]).max(),R[m][i]), big[:9])
        if idx==1: print("      boxes end at",info)
    a,b=D["low"],D["repeat"]; print("low against repeat, largest difference %.1e"%abs(a[1]-b[1]).max())
    a,b=D["repeat"],D["half-step"]; m=(a[0]>2)&(a[0]<24); print("half-step/repeat 2-24M: rms ratio %.3f, correlation %.3f"%(np.sqrt((b[1][m]**2).mean()/(a[1][m]**2).mean()),np.corrcoef(a[1][m],b[1][m])[0,1]))
