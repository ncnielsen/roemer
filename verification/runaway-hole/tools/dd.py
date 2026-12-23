import numpy as np
def load(r):
    d=np.loadtxt(f'/home/ncn/runs/runaway/diag/{r}.txt'); _,i=np.unique(d[:,0],return_index=True); return d[i]
