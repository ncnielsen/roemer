"""Our Psi4 at t = 55 and 110 against the number of rings on the sphere: rings.py OURS_FOLDER (medium; psi4.py on the saved states, level 2, 4th order)"""
import os, sys
import h5py, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from psi4 import *
O = [n if n in ('chi', 'K') else ('gt_' if n[0] == 'g' else 'At_') + n[1:] for n in FIELDS]
H = sys.argv[1] + '/'  # OURS folder of the medium run
w = h5py.File(H + 'medium.h5')['waves']
def modes(psi, th, ph, W): return [-np.sum(W * np.conj(sylm(l, m, th, ph)) * psi).real for l, m in ((2, 0), (4, 0), (4, 4))]
import sys
for n in (1,2):
  with h5py.File(H+f'medium_fields_8/00000{n}.h5') as f:
    t=float(f.attrs['time']); g=f['level2_box1']; b=(g.attrs['origin_xyz'],float(g.attrs['spacing']),np.stack([g[k][:] for k in O]))
  s=sample_from_blocks([b])
  for r in (25,30,35,40):
    i=np.argmin(abs(w['t'][:]-t)); print(f't {t} r {r}  own     ',['%+.2e'%w[f'r{r}_{k}_re'][i] for k in ('l2m0','l4m0','l4m4')])
    for nt in (8,10,12,14,16,20,24,32,48,64):
      th,ph,W=sphere(nt,2*nt); X=r*np.stack([np.sin(th)*np.cos(ph),np.sin(th)*np.sin(ph),np.cos(th)],1)
      print(f'   {nt:3} x {2*nt:3}',['%+.2e'%v for v in modes(psi4_points(s,X,(0,0,0),1.0,4),th,ph,W)])
