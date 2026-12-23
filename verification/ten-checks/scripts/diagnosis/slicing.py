"""1+log slicing of flat space on a circle, zero shift: alpha, a = sqrt(gamma_xx), K = K^x_x. Fourier derivatives, RK4. No code of the solver.
usage: slicing.py A N T_end [courant] [every] [shifted]"""
import numpy as np, sys
A=float(sys.argv[1]);N=int(sys.argv[2]);T=float(sys.argv[3]);C=float(sys.argv[4]) if len(sys.argv)>4 else .25;ev=float(sys.argv[5]) if len(sys.argv)>5 else 10
sh=len(sys.argv)>6
x=np.arange(N)/N;k=np.fft.rfftfreq(N,1/N)*2j*np.pi;k[-1]=0
mask=(np.arange(N//2+1)<=N//3)
D=lambda f:np.fft.irfft(k*np.fft.rfft(f),N)
F=lambda f:np.fft.irfft(mask*np.fft.rfft(f),N)
s,c=np.sin(2*np.pi*x),np.cos(2*np.pi*x)
if sh: g=1+A*s; al=1/np.sqrt(g)    # shifted wave: gxx = 1 + A sin, alpha = 1/sqrt(gxx), Kxx = -pi A cos/sqrt(gxx)
else:  g=1+A*s; al=np.sqrt(g)
K=-np.pi*A*c/np.sqrt(g)/g*(1 if sh else -1)
u=np.array([al,np.sqrt(g),K])
def rhs(u):
    al,a,K=u
    return np.array([-2*al*K,-al*a*K,F(-D(D(al)/a)/a+al*K*K)])
dt=C/N; n=round(ev/dt)
print('# T  alpha_min alpha_max  K_mean K_rms a_min a_max tail')
for o in range(round(T/ev)+1):
    if o:
        for _ in range(n):
            k1=rhs(u);k2=rhs(u+dt/2*k1);k3=rhs(u+dt/2*k2);k4=rhs(u+dt*k3);u=u+dt/6*(k1+2*k2+2*k3+k4)
    sp=abs(np.fft.rfft(u[2]))
    if not np.isfinite(u).all(): print('# non-finite at',o*ev);break
    # proper-volume mean of K
    print('%g %.10f %.10f %.4e %.4e %.8f %.8f %.1e'%(o*ev,u[0].min(),u[0].max(),(u[2]*u[1]).mean()/u[1].mean(),np.sqrt((u[2]**2).mean()),u[1].min(),u[1].max(),sp[N//4:N//3].max()/sp.max()),flush=True)
