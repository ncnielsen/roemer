import sys; sys.path.insert(0,'<SCRATCH>/areas/eos-mhd/py')
import h5py, numpy as np
D='<SCRATCH>/areas/eos-mhd/runs/out_'
for c in('good','dpdrhoe_negative_everywhere','dpderho_NaN_everywhere'):
    h=h5py.File(D+f'{c}/{c}.h5','r'); L=[]; h.visititems(lambda n,o: L.append((n,o)) if isinstance(o,h5py.Dataset) else None)
    if c=='good': print([(n,o.shape) for n,o in L][:14]); print({k:(v if np.size(v)<20 else '...') for k,v in list(h.attrs.items())[:3]})
    for n,o in L:
        if any(k in n for k in('rho_max','max_density','rho_c','kinetic','v_max','lapse')) and o.ndim==1: print(c,n,np.array2string(o[()][[0,len(o)//2,-1]],precision=6))
