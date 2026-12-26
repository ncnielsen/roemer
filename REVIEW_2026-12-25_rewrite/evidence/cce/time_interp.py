# relative errors, for e^{i w t} sampled every D, of the 8-point Lagrange polynomial of the record (value and derivative; stencil as in
# worldtube.rs slice(): start = i - 4) and of the other route (9-point central difference at the samples, then 10-point interpolation)
import numpy as np
def lag(xs,x):
    n=len(xs); w=np.zeros(n); d=np.zeros(n)
    for a in range(n):
        w[a]=np.prod([(x-xs[b])/(xs[a]-xs[b]) for b in range(n) if b!=a])
        d[a]=sum(1/(xs[a]-xs[c])*np.prod([(x-xs[b])/(xs[a]-xs[b]) for b in range(n) if b not in(a,c)]) for c in range(n) if c!=a)
    return w,d
fd=np.array([1/280,-4/105,1/5,-4/5,0,4/5,-1/5,4/105,-1/280])
print("w*D   w(D=.5)  val8     der8     | fd9+10pt der | jump of der8 at a sample | FD4 d/dr at k h=w*D*2 (h=1)")
for wD in (0.135,0.27,0.55,0.8,1.0,1.25):
    v=d=e=0
    for x in np.linspace(0,1,41):
        xs=np.arange(-3,5); w,dw=lag(xs,x); f=np.exp(1j*wD*xs)
        v=max(v,abs(w@f-np.exp(1j*wD*x))); d=max(d,abs(dw@f-1j*wD*np.exp(1j*wD*x))/wD)
        xs=np.arange(-4,6); w,_=lag(xs,x); g=np.exp(1j*wD*xs)*(fd@np.exp(1j*wD*np.arange(-4,5)))
        e=max(e,abs(w@g-1j*wD*np.exp(1j*wD*x))/wD)
    l=lag(np.arange(-4,4),0)[1]@np.exp(1j*wD*np.arange(-4,4)); r=lag(np.arange(-3,5),0)[1]@np.exp(1j*wD*np.arange(-3,5))
    k=2*wD; keff=(8*np.sin(k)-np.sin(2*k))/6
    print(f"{wD:5.3f} {2*wD:5.2f}   {v:.1e}  {d:.1e}  | {e:.1e}      | {abs(l-r)/wD:.1e}                 | {keff/k-1:+.1%}")
