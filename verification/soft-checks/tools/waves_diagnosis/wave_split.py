import os, sys   # needs CCE_DIR (binary_r1_cce_long.h5 and its two `roemer cce` outputs) and SXS_H22 (see ../judge.py)
from wave_energy import *
def lin(x,q): i=np.clip(np.floor(q).astype(int),0,len(x)-2); s=q-i; return x[i]*(1-s)+x[i+1]*s
def cub(x,q):
    i=np.clip(np.floor(q).astype(int),1,len(x)-3); s=q-i
    return x[i-1]*(-s*(s-1)*(s-2)/6)+x[i]*((s+1)*(s-1)*(s-2)/2)+x[i+1]*(-(s+1)*s*(s-2)/2)+x[i+2]*((s+1)*s*(s-1)/6)
def fou(x,q):  # trigonometric interpolation (tapered copy padded)
    n=4*len(x); f=np.fft.fft(x,n); k=np.fft.fftfreq(n)*2*np.pi; return np.array([np.dot(f,np.exp(1j*k*a))/n for a in q])
for run in ('binary_r1','binary_r1m','binary_r1f'):
    t,rr,d=load(S+run+'.h5'); g=np.arange(0,int(t[-1])+1)*1.0; d={k:np.interp(g,t,v.real)+1j*np.interp(g,t,v.imag) for k,v in d.items()}
    u=g-star(50); u=u[u>=-star(30)]
    out=[]
    for nm,f in (('linear',lin),('cubic',cub),('Fourier',fou)):
        P={k:f(A(k[0])*v,u+star(k[0])) for k,v in d.items()}
        for o in (1,2):
            X={(l,m):np.linalg.lstsq(np.vander([1/A(r) for r in rr],o+1,increasing=True),np.array([P[r,l,m] for r in rr]),rcond=None)[0][0] for l,m in modes}
            w=(u>20)*np.where(u<30,.5*(1-np.cos(np.pi*np.clip((u-20)/10,0,1))),1)
            j=(u>-star(30))&(u<=20)
            out.append(f'{nm} o{o}: all {sum(E(x,1.,.0659) for x in X.values()):.5f}, from u=20 {sum(E(x*w,1.,.0659) for x in X.values()):.5f}')
    print(run,*out,sep='\n   ')
print('=== M/48: E and J, and the (2,2) energy about the peak')
def EJ(X,w0=.0659,c=None):
    e=j=0
    for (l,m),x in X.items():
        i1=ffi(x,1.,w0); i2=ffi(i1,1.,w0); e+=np.sum(abs(i1)**2)/16/np.pi; j+=m*np.sum(np.imag(np.conj(i1)*i2))/16/np.pi
    return round(float(e),5),round(float(j),4)
s=np.loadtxt(os.environ['SXS_H22']); us=np.arange(s[-1,0]-2000,s[-1,0],.1); hs=np.interp(us,s[:,0],s[:,1])+1j*np.interp(us,s[:,0],s[:,2]); ns=np.gradient(hs,us); pk=us[np.argmax(abs(ns))]
def band(t,n2,a,b): z=np.linspace(a,b,4000); return 2/16/np.pi*np.trapezoid(np.interp(z,t,n2),z)
print('SXS (2,+-2) -165..-100, -100..-20, -20..25:',[round(float(band((us-pk)*M,abs(ns)**2,a,b)),5) for a,b in ((-165,-100),(-100,-20),(-20,25))])
for nm,f in (('cubic',cub),('Fourier',fou)):
    P={k:f(A(k[0])*v,u+star(k[0])) for k,v in d.items()}
    for o in (1,2):
        X={(l,m):np.linalg.lstsq(np.vander([1/A(r) for r in rr],o+1,increasing=True),np.array([P[r,l,m] for r in rr]),rcond=None)[0][0] for l,m in modes}
        i=ffi(X[2,2],1.,.0659); uf=np.arange(u[0],u[-1],.1); a2=abs(cub(i,uf-u[0]))**2; p=uf[np.argmax(a2)]
        print(nm,o,'whole',EJ(X),*[f'| from {c}: {EJ({k:x*np.where(u<c,0,.5*(1-np.cos(np.pi*np.clip((u-c)/10,0,1)))) for k,x in X.items()})}' for c in (10,20,40)],'| (2,2):',[round(float(band(uf-p,a2,a,b)),5) for a,b in ((-165,-100),(-100,-20),(-20,25))])
import h5py
for w in ('w6','w7'):
    g=h5py.File(os.environ['CCE_DIR']+f'/memory_judge2_{w}.h5'); n,h=g['news'],g['strain']; uu=n['u'][:]; q=lambda z,l,m:z[f'l{l}m{m}_re'][:]+1j*z[f'l{l}m{m}_im'][:]
    pk=uu[np.argmax(abs(q(n,2,2)))]; k=(uu>pk-165)&(uu<pk+30); dt=uu[1]-uu[0]
    j=sum(m*np.sum(np.imag(np.conj(q(n,l,m))*q(h,l,m))[k])*dt for l,m in modes)/16/np.pi
    print('CCE M/32',w,'J over -165..30:',round(float(j),4),'E',round(float(sum(np.sum(abs(q(n,l,m)[k])**2) for l,m in modes)*dt/16/np.pi),5))
