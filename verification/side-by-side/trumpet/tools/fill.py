"""Writes the exact slice at rest (../../../stationary-trumpet/exact_slice.py, beside this file or on the path) into a file of start data of the Einstein
Toolkit: fill.py GRID_FOLDER OUT.h5 C [FOLDER OF exact_slice.py], reads GRID_FOLDER/*.h5 (any start data on the wanted grid, written by the Toolkit itself), writes OUT.h5.
Proper distance along the radius q R/r dr, curvature along it db/dR, across it b/R; b the shift along the normal. C: the hole's place."""
import sys,glob,shutil,os,h5py,numpy as np
sys.path.insert(0,sys.argv[4] if len(sys.argv)>4 else '.')
import exact_slice as S
C=float(sys.argv[3])  # the hole off the points
with h5py.File(sys.argv[2],'w') as out:
  for p in glob.glob(sys.argv[1]+'/*.h5'):
    v=os.path.basename(p)[:-3]
    with h5py.File(p) as f:
      for n in f:
        if n.startswith('Parameters'):
            if n not in out: f.copy(n,out)
            continue
        f.copy(n,out); d=out[n]; o,h=d.attrs['origin'],d.attrs['delta']
        z,y,x=np.meshgrid(*[o[a]+h[a]*np.arange(d.shape[2-a])-C for a in (2,1,0)],indexing='ij')
        r=np.sqrt(x*x+y*y+z*z); e=S.exact(r.ravel()); G=lambda k: np.asarray(e[k]).reshape(r.shape)
        R,q,a=G('areal'),G('q'),G('alpha'); b=S.normal_shift(a,R); da=S.lapse(R.ravel())[1].reshape(r.shape)
        X=dict(x=x/r,y=y/r,z=z/r); gt=(R/r)**2
        gr=(q*R/r)**2
        kr=b*(da/2-2/R)*gr; kt=b/R*gt
        if v=='alp': w=a
        elif v[:4]=='beta': w=r*b/(R*q)*X[v[4]]
        else:
          i,j=v[1],v[2]; P,T=(gr,gt) if v[0]=='g' else (kr,kt); w=(P-T)*X[i]*X[j]+(T if i==j else 0)
        d[...]=w
        if v=='alp': print('K check',np.abs(b*da/2-G('K')).max())
