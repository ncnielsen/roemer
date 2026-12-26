import h5py, sys, glob, numpy as np
def show(g, ind=0):
    for k in g:
        o=g[k]
        if isinstance(o,h5py.Group): print(' '*ind+k+'/', dict((a, (str(v)[:80])) for a,v in o.attrs.items() if a not in ('run_file',)) if ind<4 else ''); show(o,ind+2)
        else: print(' '*ind+k, o.shape, np.array(o)[:3] if o.size<2000 else '')
for f in sys.argv[1:]:
    print('==',f)
    with h5py.File(f) as h: show(h)
