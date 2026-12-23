import h5py,numpy as np
import os
R=os.path.join(os.path.dirname(os.path.abspath(__file__)),'../../../orbiting-binary/results/')
M=1.01
modes=[(l,m) for l in (2,3,4) for m in range(-l,l+1)]
A=lambda r:r*(1+M/2/r)**2
star=lambda r:A(r)+2*M*np.log(A(r)/2/M-1)
def ffi(x,dt,w0):
    n=len(x);w=2*np.pi*np.fft.fftfreq(n,dt);a=np.where(abs(w)<w0,np.where(w<0,-w0,w0),w);return np.fft.ifft(np.fft.fft(x)/(1j*a))
def load(p,grp='waves',rr=(30,40,50)):
    g=h5py.File(p)[grp];t=g['t'][:];T=np.arange(0,int(t[-1])+1)*1.0
    from scipy.interpolate import CubicSpline
    return T,{(r,l,m):CubicSpline(t,g[f'r{r}_l{l}m{m}_re'][:]+1j*g[f'r{r}_l{l}m{m}_im'][:])(T) for r in rr for l,m in modes}
def fou(x,q):
    n=4*len(x);f=np.fft.fft(x,n);k=np.fft.fftfreq(n)*2*np.pi;return np.array([np.dot(f,np.exp(1j*k*a))/n for a in q])
def nak(x,r,l,dt,w0,o=2,tet=True):
    Q=A(r);i1=ffi(x,dt,w0);y=x-(l-1)*(l+2)/2/Q*i1
    if o==2:y=y+(l-1)*(l+2)*(l*l+l-4)/8/Q**2*ffi(i1,dt,w0)-3*M/2/Q**2*i1
    return (1-2*M/Q)*y if tet else y
def EJ(X,dt,w0,wm=False):
    e=j=0
    for (l,m),x in X.items():
        w=w0*max(1,abs(m))/2 if wm else w0
        i1=ffi(x,dt,w);i2=ffi(i1,dt,w);e+=np.sum(abs(i1)**2)*dt;j+=m*np.sum(np.imag(np.conj(i1)*i2))*dt
    return e/16/np.pi,j/16/np.pi
