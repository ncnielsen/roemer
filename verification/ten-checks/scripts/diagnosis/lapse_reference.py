"""The independent lapse for rows 3', 4', 6': the equations of slicing.py (1+log slicing of flat space, zero shift, Fourier derivatives, no code of the
solver); extremes over the points of the solver's grids of 50, 100 and 200 points, and the conserved integral of singular.py.
usage: lapse_reference.py A N T_end every plain|shifted      (N a multiple of 200)"""
import numpy as np, sys
from scipy.special import expi
A=float(sys.argv[1]);N=int(sys.argv[2]);T=float(sys.argv[3]);ev=float(sys.argv[4]);sh=sys.argv[5]=='shifted'
assert N%200==0 and sys.argv[5] in('plain','shifted')
x=np.arange(N)/N;k=np.fft.rfftfreq(N,1/N)*2j*np.pi;k[-1]=0
mask=(np.arange(N//2+1)<=N//3)
D=lambda f:np.fft.irfft(k*np.fft.rfft(f),N)
F=lambda f:np.fft.irfft(mask*np.fft.rfft(f),N)
g=1+A*np.sin(2*np.pi*x); al=1/np.sqrt(g) if sh else np.sqrt(g)
u=np.array([al,np.sqrt(g),(-1 if sh else 1)*np.pi*A*np.cos(2*np.pi*x)/g**1.5]); f0=u[1]*np.exp(-al/2)
def rhs(u):
    al,a,K=u
    return np.array([-2*al*K,-al*a*K,F(-D(D(al)/a)/a+al*K*K)])
dt=.25/N; n=round(ev/dt)
print('# T min50 max50 min100 max100 min200 max200 I tail')
for o in range(round(T/ev)+1):
    if o:
        for _ in range(n):
            k1=rhs(u);k2=rhs(u+dt/2*k1);k3=rhs(u+dt/2*k2);k4=rhs(u+dt*k3);u=u+dt/6*(k1+2*k2+2*k3+k4)
    if not np.isfinite(u).all(): print('# non-finite at',o*ev);break
    sp=abs(np.fft.rfft(u[2]))
    print('%g'%(o*ev),*['%.12f'%f(u[0][::N//m]) for m in(50,100,200) for f in(np.min,np.max)],'%.12f'%(f0*expi(u[0]/2)).mean(),'%.1e'%(sp[N//4:N//3].max()/sp.max()),flush=True)
