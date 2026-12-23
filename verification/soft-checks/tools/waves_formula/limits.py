import numpy as np
def f(l,w,M,R):
    lam=(l-1)*(l+2); p=0; a=1+0j; s=a; last=9e9
    for k in range(40):
        n=((k*k-3*k-lam)*a-2*M*(k-2)*(k-4)*p)/(2j*w*(k+1)); t=n*R**-(k+1.)
        if k>4 and (abs(t)>last or abs(t)<1e-16): break
        last=abs(t); s+=t; p,a=a,n
    return s
M=1.
for r in (30,50,100):
    R=r*(1+M/2/r)**2
    for w in (.08,.1,.12,.15,.2,.3,.5):
        out=[]
        for l in (2,3,4):
            lam=(l-1)*(l+2)
            for o in (1,2):
                g=f(l,w,M,R)*(1-lam/2/R*(1j/w)+(lam*(l*l+l-4)/8/R**2*(-1/w**2) if o==2 else 0))
                out.append(100*(abs(g)**2-1))
        print(r,w,'wR=%.1f'%(w*R),' energy err %% l=2,3,4 (o1 o2):',' '.join('%+7.2f'%x for x in out))
