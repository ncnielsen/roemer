"""Peaks and growth of check 5: periods.py FOLDER with low.csv, medium.csv, high.csv (new-checks-0.16c). For ../../LISTS.md."""
import sys
import numpy as np
for f in ("low","medium","high"):
    d=np.genfromtxt(f"{sys.argv[1]}/{f}.csv",delimiter=",",skip_header=1)
    t=d[:,0]
    for c,n in((1,"constraint"),(2,"metric")):
        y=d[:,c]; k=t>=100; x=t[k]; z=np.log(y[k])
        best=None
        for P in np.arange(40,500,1.):
            A=np.stack([x*0+1,x,x**2,np.sin(2*np.pi*x/P),np.cos(2*np.pi*x/P)],1)
            r=z-A@np.linalg.lstsq(A,z,rcond=None)[0]
            if best is None or r@r<best[0]: best=(r@r,P)
        A=np.stack([x*0+1,x,x**2],1); r0=z-A@np.linalg.lstsq(A,z,rcond=None)[0]
        s=np.polyfit(x[x>=800],z[x>=800],1)[0]; s2=np.polyfit(x,z,1)[0]
        pk=[int(x[i]) for i in range(1,len(x)-1) if z[i]>z[i-1] and z[i]>=z[i+1]]
        print(f,n,"period",best[1],"explains",round(1-best[0]/(r0@r0),2),"e-fold all",round(1/s2),"last200",round(1/s),"peaks",pk)
