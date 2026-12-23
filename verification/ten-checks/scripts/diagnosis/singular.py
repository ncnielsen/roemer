"""When does the 1+log wave of slicing.py become singular? The same equations; every `ev` crossing times the largest |dK/dx| and
|d alpha/dx| (also per proper length), the conserved integral I = ∫ sqrt(gxx) exp(-alpha/2) dx-type quantity and the tail of the spectrum.
Conserved: with zero shift, a = f(x) exp(alpha/2) (d ln a/dt = -alpha K = (1/2) d alpha/dt), and flat space gives d/dt ∫ a K dx = 0 (∫ aK dx = 0);
so d/dt ∫ f G(alpha) dx = -2 ∫ f G' alpha K dx vanishes for G' alpha = exp(alpha/2), G = Ei(alpha/2). A uniform lapse alpha_u on a slice of length L has a = f exp(alpha_u/2).
usage: singular.py A N T_end [courant] [every]"""
import numpy as np, sys
from scipy.special import expi
A=float(sys.argv[1]);N=int(sys.argv[2]);T=float(sys.argv[3]);C=float(sys.argv[4]) if len(sys.argv)>4 else .25;ev=float(sys.argv[5]) if len(sys.argv)>5 else 5
x=np.arange(N)/N;k=np.fft.rfftfreq(N,1/N)*2j*np.pi;k[-1]=0
mask=(np.arange(N//2+1)<=N//3)
D=lambda f:np.fft.irfft(k*np.fft.rfft(f),N)
F=lambda f:np.fft.irfft(mask*np.fft.rfft(f),N)
g=1+A*np.sin(2*np.pi*x); al=np.sqrt(g); K=np.pi*A*np.cos(2*np.pi*x)/g**1.5
u=np.array([al,np.sqrt(g),K]); f0=np.sqrt(g)*np.exp(-al/2)
def rhs(u):
    al,a,K=u
    return np.array([-2*al*K,-al*a*K,F(-D(D(al)/a)/a+al*K*K)])
dt=C/N; n=round(ev/dt)
print('# T max|dK/dx| 1/max max|d alpha/dx| max|dK/dl| alpha_min alpha_max I int_aK length tail')
for o in range(round(T/ev)+1):
    if o:
        for _ in range(n):
            k1=rhs(u);k2=rhs(u+dt/2*k1);k3=rhs(u+dt/2*k2);k4=rhs(u+dt*k3);u=u+dt/6*(k1+2*k2+2*k3+k4)
    if not np.isfinite(u).all(): print('# non-finite at',o*ev);break
    al,a,K=u;dK=D(K);sp=abs(np.fft.rfft(K))
    print('%g %.6g %.6g %.6g %.6g %.8f %.8f %.10f %.2e %.10f %.1e'%(o*ev,abs(dK).max(),1/abs(dK).max(),abs(D(al)).max(),abs(dK/a).max(),al.min(),al.max(),(f0*expi(al/2)).mean(),(a*K).mean(),a.mean(),sp[N//4:N//3].max()/sp.max()),flush=True)
# what a uniform lapse would need: I = M Ei(alpha_u/2) with M = ∫f, against a slice of length 1: M exp(alpha_u/2) = 1
from scipy.optimize import brentq
M=f0.mean();I=(f0*expi(np.sqrt(g)/2)).mean()
print('# uniform lapse that keeps I: %.6f; that gives a straight slice the length 1: %.6f'%(brentq(lambda q:M*expi(q/2)-I,.2,3),2*np.log(1/M)))
