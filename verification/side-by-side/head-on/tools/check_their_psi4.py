"""The other code's own Psi4 beside psi4.py on its saved whole states: check_their_psi4.py FOLDER H (level of the spheres, 1.2 for coarse)"""
import os,sys,h5py,numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from psi4 import *
H=sys.argv[1]+'/'; DX=float(sys.argv[2])
MAP=dict(chi='chi',gxx='gxx',gxy='gxy',gxz='gxz',gyy='gyy',gyz='gyz',gzz='gzz',Axx='Axx',Axy='Axy',Axz='Axz',Ayy='Ayy',Ayz='Ayz',Azz='Azz')
for n in (1,2):
  with h5py.File(H+f'ho.out3.0000{n}.athdf') as f:
    names=[v.decode().split('.')[-1] for v in f.attrs['VariableNames']]
    if n==1: print(names)
    q=f['hydro']; T=float(f.attrs['Time']); L=f['Levels'][:]; x,y,z=(f[k][:] for k in ('x1v','x2v','x3v'))
    B=[]
    for b in range(len(L)):
        dx=x[b,1]-x[b,0]
        c=max(abs(x[b]).min(),abs(y[b]).min(),abs(z[b]).min())
        if c>50 or abs(x[b]).max()**2+abs(y[b]).max()**2+abs(z[b]).max()**2<22**2: continue
        D=q[:,b].astype(float); g=lambda s:D[names.index(s)]
        arr=np.stack([g(MAP[k]) if k!='K' else g('Khat')+2*g('Theta') for k in FIELDS])
        B.append(((x[b,0],y[b,0],z[b,0]),dx,arr))
  s=sample_from_blocks(B,mirror=True)
  for r in (25,30,35,40,45):
    d=np.loadtxt(H+f'wave_r{r:.2f}.txt'); hd=open(H+f'wave_r{r:.2f}.txt').readline()
    i=np.argmin(abs(d[:,1]-T)); own=np.interp(T,d[:,1],d[:,6])
    for h in (DX,): 
        m=psi4_modes(s,r,(0,0,0),h,lmax=2)
        print('t',round(T,3),'r',r,'psi4.py l2m0 %.5e'%m[2,0].real,'im %.0e'%m[2,0].imag,'own %.5e'%own,'ratio %.5f'%(own/m[2,0].real),'psi4.py l2m2 %.5e'%m[2,2].real,flush=True)
