"""E of R1 at M/32, M/38, M/48: roemer's method re-implemented, then one ingredient changed at a time."""
import h5py, numpy as np
import os; S=os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../../orbiting-binary/results/'); M=1.01; EADM=.996
modes=[(l,m) for l in (2,3,4) for m in range(-l,l+1)]
def ffi(x,dt,w0,pad=1):
    n=len(x)*pad; w=2*np.pi*np.fft.fftfreq(n,dt); f=np.fft.fft(x,n); a=np.where(abs(w)<w0,np.where(w<0,-w0,w0),w)
    return np.fft.ifft(f/(1j*a))[:len(x)]
def load(p,serie='waves'):
    g=h5py.File(p)[serie]; t=g['t'][:]; rr=[30,40,50]
    return t,rr,{(r,l,m):g[f'r{r}_l{l}m{m}_re'][:]+1j*g[f'r{r}_l{l}m{m}_im'][:] for r in rr for l,m in modes}
A=lambda r:r*(1+M/2/r)**2
star=lambda r:A(r)+2*M*np.log(A(r)/2/M-1)
def E(x,dt,w0,cut=0): i=ffi(x,dt,w0); return np.sum(abs(i[cut:])**2)*dt/16/np.pi
if __name__=='__main__':
    for run in ('binary_r1','binary_r1m','binary_r1f'):
        t,rr,d=load(S+run+'.h5'); dt=t[1]-t[0]; w0=.0659
        h=h5py.File(S+run+'.h5')['horizon_3']; k=(h['t'][:]>=220)&(h['t'][:]<=250); bal=EADM-np.nanmean(h['M_H'][:][k])
        print(run,'mass balance E_ADM-M_H =',round(bal,5),' raw E(r):',[round(sum(E(A(r)*d[r,l,m],dt,w0) for l,m in modes),5) for r in rr])
    def even(t,d,dt=1.0):
        g=np.arange(0,int(t[-1])+1)*dt; return g,{k:np.interp(g,t,v.real)+1j*np.interp(g,t,v.imag) for k,v in d.items()}
    def d_at(x,rs,t,u): 
        # band-limited resampling of a uniformly sampled record at t=u+rs (cubic: 4-point Lagrange)
        q=(u+rs-t[0])/(t[1]-t[0]); i=np.clip(np.floor(q).astype(int),1,len(t)-3); s=q-i
        return x[i-1]*(-s*(s-1)*(s-2)/6)+x[i]*((s+1)*(s-1)*(s-2)/2)+x[i+1]*(-(s+1)*s*(s-2)/2)+x[i+2]*((s+1)*s*(s-1)/6)
    def nakano(x,r,l,dt,w0,second=True):   # x = R psi4
        R=A(r); i1=ffi(x,dt,w0); y=x-(l-1)*(l+2)/2/R*i1
        if second: y=y+(l-1)*(l+2)*(l*l+l-4)/8/R**2*ffi(i1,dt,w0)-3*M/2/R**2*i1
        return (1-2*M/R)*y
    def win(u,a,b,tap=10):
        c=lambda z:.5*(1-np.cos(np.pi*np.clip(z/tap,0,1))); return c(u-a)*c(b-u)
    for run in ('binary_r1','binary_r1m','binary_r1f'):
        t,rr,d=load(S+run+'.h5'); t,d=even(t,d); dt=1.0; w0=.0659; print('=====',run)
        u=np.arange(0,t[-1]-star(50)-2,dt)
        P={k:d_at(A(k[0])*v,star(k[0]),t,u) for k,v in d.items()}
        def tot(f,sel=modes): return round(float(sum(f(l,m) for l,m in sel)),5)
        ex=lambda l,m,o:np.linalg.lstsq(np.vander([1/A(r) for r in rr],o+1,increasing=True),np.array([P[r,l,m] for r in rr]),rcond=None)[0][0]
        for a in (0,20,40):
            W=win(u,a,u[-1],10 if a else 1)
            for w in (.03,.0659,.1):
                print(f'u>{a:2d} w0={w}: r=',[tot(lambda l,m:E(P[r,l,m]*W,dt,w)) for r in rr],'o1',tot(lambda l,m:E(ex(l,m,1)*W,dt,w)),'o2',tot(lambda l,m:E(ex(l,m,2)*W,dt,w)),'| finite-radius formula 1/r:',[tot(lambda l,m:E(nakano(P[r,l,m]*W,r,l,dt,w,False),dt,w)) for r in rr],'1/r2:',[tot(lambda l,m:E(nakano(P[r,l,m]*W,r,l,dt,w),dt,w)) for r in rr])
        print('only x(1-2M/R):',[tot(lambda l,m:E((1-2*M/A(r))*P[r,l,m],dt,.0659)) for r in rr])
