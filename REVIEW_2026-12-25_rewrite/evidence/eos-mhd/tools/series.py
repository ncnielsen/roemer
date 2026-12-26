import sys; sys.path.insert(0,'<SCRATCH>/areas/eos-mhd/py')
import h5py, glob, numpy as np
for c in('good','dpdrhoe_negative_everywhere','dpderho_NaN_everywhere'):
    for f in glob.glob(f'<SCRATCH>/areas/eos-mhd/runs/out_{c}/*.h5'):
        h=h5py.File(f,'r'); names=[]; h.visititems(lambda n,o: names.append((n,o)) if isinstance(o,h5py.Dataset) else None)
        for n,o in names:
            if 'fluid' in n and o.ndim==2 and 'interv' not in n and 'zero' not in n:
                cols=[x.decode() if isinstance(x,bytes) else str(x) for x in o.attrs.get('columns',[])]; print(c,n,o.shape,cols[:12]); print('  first',np.array2string(o[0][:12],precision=5)); print('  last ',np.array2string(o[-1][:12],precision=5))
