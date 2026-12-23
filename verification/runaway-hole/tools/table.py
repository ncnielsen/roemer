import sys,numpy as np
from dd import load
S=dict(T10a=[.05,.01,.09])
for r in sys.argv[1:]:
    d=load(r); t=d[:,0]; x=d[:,1:4]; o=[]
    for T in (20,40,60,80,100):
        i=abs(t-T).argmin(); a=abs(t-(T-5)).argmin()
        o.append('%8.4f %.5f'%(np.linalg.norm(x[i]-S.get(r,.03)),np.linalg.norm(x[i]-x[a])/(t[i]-t[a])) if t[-1]>=T-.6 else '   -       -   ')
    print('%-7s'%r,' | '.join(o),' last t',t[-1])
