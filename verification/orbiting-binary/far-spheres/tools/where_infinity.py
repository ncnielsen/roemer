"""Not judged: by mode how far the two codes part, and the (2,2) news and Psi4 against the catalogue by window, at infinity and straight from the sphere. Needs ~/runs/far_spheres. where_infinity.py"""
import sys,os,runpy,io,contextlib,h5py,numpy as np
H=os.path.expanduser; W=H('~/runs/far_spheres/'); J=H('~/git/roemer-pair/verification/orbiting-binary/blind-q2/tools/judge_q2_cce.py')
def rd(p,g,l,m):
    with h5py.File(p) as f: g=f[g]; return g['u'][:], g[f'l{l}m{m}_re'][:]+1j*g[f'l{l}m{m}_im'][:]
print('codes apart, over largest (2,2), t 20..298, by mode')
for r in (70,50):
  for q in ('news','strain'):
    t,a22=rd(W+f'other_way/r{r}/ours.h5',q,2,2); top=abs(a22[t>20]).max(); G=np.arange(20,298,.2); s=[]
    for l in (2,3,4):
      for m in range(0,l+1):
        x=[np.interp(G,*rd(W+f'other_way/r{r}/{n}.h5',q,l,m)) for n in ('ours','T1','T3')]
        s.append(f'{l}{m}: {abs(x[0]-x[1]).max()/top:.1e} {abs(x[0]-x[2]).max()/top:.1e} max {abs(x[0]).max()/top:.1e} {abs(x[1]).max()/top:.1e}')
    print(r,q,' | '.join(s))
for r in (70,50):
  for l in (2,4):
    print(r,f'h{l}0 re at 50,100,150,200,250,298:',*[n+' '+' '.join('%.4f'%v for v in np.interp([50,100,150,200,250,298],rd(W+f'other_way/r{r}/{n}.h5','strain',l,0)[0],rd(W+f'other_way/r{r}/{n}.h5','strain',l,0)[1].real)) for n in ('ours','T1','T3')],sep='  ')
# Psi4, news, by windows
sys.argv=['j',W+'other_way/r70/ours.h5',W+'other_way/r50/ours.h5',W+'1132.npz','--mass','1.01']
with contextlib.redirect_stdout(io.StringIO()): g=runpy.run_path(J)
M=1.01; tr,nr,hr=g['tr'],g['nr'],g['hr']; tr0=g['tr0']; d=g['d_dt']; pk=g['peak']; cmpf=g['compare']; gl=cmpf.__globals__
psir=-d(tr,nr[2,2])
def show(name,t,news,psi):
    out=[]
    for lo in (-150,-100,-50):
        gl['LO']=lo
        t0=pk(t,news)[0]; out.append(f'{lo}: news {cmpf(t,news,t0,tr,nr[2,2],tr0)[0]:.2e} Psi4 {cmpf(t,psi,t0,tr,psir,tr0)[0]:.2e}')
    print(name,' | '.join(out))
for r in (70,50):
  for n in ('ours','T1'):
    t,y=rd(W+f'other_way/r{r}/{n}.h5','news',2,2); t=t/M; show(f'r={r} {n} at infinity',t,y,-d(t,y))
# Cauchy Psi4 at finite radius, integrated once in frequency
with h5py.File(W+'fine.h5') as f:
    s=f['waves_4']; t=s['t'][:]/M
    for r in (50,70):
        p=(s[f'r{r}_l2m2_re'][:]+1j*s[f'r{r}_l2m2_im'][:])*r
        k=t>45+0*r; tt=np.arange(max(20,r-10),t[-1],.1); pp=np.interp(tt,t,p.real)+1j*np.interp(tt,t,p.imag)
        n=len(tt); w=np.ones(n); a=300; w[:a]=np.sin(np.linspace(0,np.pi/2,a))**2; w[-a:]=np.cos(np.linspace(0,np.pi/2,a))**2
        pp=pp*w; F=np.fft.fft(pp,4*n); om=2*np.pi*np.fft.fftfreq(4*n,.1)
        for sg in (1,):
          for o0 in (.05,.08):
            Q=np.where(abs(om)<o0,np.sign(om+1e-30)*o0,om); N=np.fft.ifft(-F/(1j*Q))[:n]
            show(f'r={r} Psi4 at the sphere, integrated once, cut {o0}',tt,N,pp)
