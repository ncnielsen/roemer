import os, sys   # needs CCE_DIR (binary_r1_cce_long.h5 and its two `roemer cce` outputs) and SXS_H22 (see ../judge.py)
import io,contextlib,h5py,numpy as np
from wave_energy import *
L=os.environ['CCE_DIR']+'/'
def cum(u,n2): return np.r_[0,np.cumsum(.5*(n2[1:]+n2[:-1])*np.diff(u))]/16/np.pi
bins=[-165,-150,-135,-100,-50,-20,0,30]
def show(lab,u,n2,l): 
    c=cum(u,n2); print(f'{lab:34s}',*[f'{np.interp(b,u,c)-np.interp(a,u,c):.5f}' if a>=u[0]-1 else '   -   ' for a,b in zip(bins,bins[1:])],' -135..30:',f'{np.interp(30,u,c)-np.interp(-135,u,c):.5f}')
f=h5py.File(L+'binary_r1_cce_long.h5'); print('M/32 long run: mass balance',.996-np.nanmean(f['horizon_3']['M_H'][:][(f['horizon_3']['t'][:]>=220)&(f['horizon_3']['t'][:]<=250)]))
print('bins (code units about the psi4/news peak)',bins)
for sel,name in (([(2,2),(2,-2)],'(2,+-2)'),(modes,'l<=4')):
    for w,r in (('w6',30),('w7',50)):
        g=h5py.File(L+f'memory_judge2_{w}.h5')['news']; u=g[[k for k in g if '_' not in k][0]][:]; N={(l,m):g[f'l{l}m{m}_re'][:]+1j*g[f'l{l}m{m}_im'][:] for l,m in modes}
        n2=sum(abs(N[k])**2 for k in sel); show(f'{name} CCE news r={r}',u-u[np.argmax(abs(N[2,2]))],n2,0)
    # psi4 of the same run, FFI over the whole record of each radius, areal R
    g=f['waves']; t=g['t'][:]; g2=np.arange(0,int(t[-1])+1)*1.0
    for r in (30,40,50):
        n2=0
        for l,m in sel:
            x=np.interp(g2,t,g[f'r{r}_l{l}m{m}_re'][:])+1j*np.interp(g2,t,g[f'r{r}_l{l}m{m}_im'][:]); i=ffi(A(r)*x,1.0,.0659); n2=n2+abs(i)**2
            if (l,m)==(2,2): pk=g2[np.argmax(abs(i))]
        show(f'{name} psi4 r={r} raw',g2-pk,n2,0)
        F=0
        for l,m in sel:
            x=A(r)*(np.interp(g2,t,g[f'r{r}_l{l}m{m}_re'][:])+1j*np.interp(g2,t,g[f'r{r}_l{l}m{m}_im'][:])); R=A(r); i1=ffi(x,1.0,.0659); i2=ffi(i1,1.0,.0659)
            y=(1-2*M/R)*(x-(l-1)*(l+2)/2/R*i1+(l-1)*(l+2)*(l*l+l-4)/8/R**2*i2)
            F=F+abs(ffi(y,1.0,.0659))**2
        show(f'{name} psi4 r={r} Nakano 1/r2',g2-pk,F,0)
s=np.loadtxt(os.environ['SXS_H22']); u=np.arange(s[-1,0]-2000,s[-1,0],.1); h=np.interp(u,s[:,0],s[:,1])+1j*np.interp(u,s[:,0],s[:,2]); n=np.gradient(h,u); q=2*abs(n)**2
pk=u[np.argmax(abs(n))]; show('(2,+-2) SXS (x 1.01)',(u-pk)*M,q,0)
