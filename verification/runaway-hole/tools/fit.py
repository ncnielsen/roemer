import sys,numpy as np
start=dict(S1=.0625,P1=.0625)
for r in sys.argv[3:]:
    a,b=float(sys.argv[1]),float(sys.argv[2])
    d=np.loadtxt(f'/home/ncn/runs/runaway/diag/{r}.txt'); t=d[:,0]; x=d[:,1:4]; s=np.linalg.norm(x-start.get(r,.03),axis=1)
    dt=t[1]-t[0]; n=max(1,round(1/dt)); v=np.linalg.norm(x[2*n:]-x[:-2*n],axis=1)/(t[2*n:]-t[:-2*n]); tm=t[n:-n]; k=(tm>=a)&(tm<=b)
    print('%-6s rate over %g..%g: %.3f  v %.4f -> %.4f   dist %s'%(r,a,b,np.polyfit(tm[k],np.log(v[k]),1)[0] if k.sum()>3 else np.nan,v[k][0] if k.any() else 0,v[k][-1] if k.any() else 0,' '.join('%g:%.4f'%(q,s[abs(t-q).argmin()]) for q in np.arange(10,t[-1]+.1,10))))
