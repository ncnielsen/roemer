"""time of gradient blow-up: width delta of the strip of analyticity from |K_k| ~ exp(-2 pi k delta)"""
import sys,re
src=open(__file__.replace('shock','slicing')).read().split("dt=C/N")[0]
exec(src)
dt=C/N;n=round(ev/dt)
for o in range(round(T/ev)+1):
    if o:
        for _ in range(n):
            k1=rhs(u);k2=rhs(u+dt/2*k1);k3=rhs(u+dt/2*k2);k4=rhs(u+dt*k3);u=u+dt/6*(k1+2*k2+2*k3+k4)
    s=abs(np.fft.rfft(u[2]))/N; q=np.arange(len(s)); m=(s>1e-11)&(q>3)&(q<N//4)
    d=np.nan
    if m.sum()>6: 
        M=np.c_[np.ones(m.sum()),np.log(q[m]),q[m]]; c_=np.linalg.lstsq(M,np.log(s[m]),rcond=None)[0]; d=-c_[2]/2/np.pi
    print('T %5.1f max|K| %.4f max|dK/dx| %.3f  strip %.5f'%(o*ev,abs(u[2]).max(),abs(D(u[2])).max(),d),flush=True)
