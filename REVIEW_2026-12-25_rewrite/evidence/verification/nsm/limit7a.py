# limit of the merger time of the comparison series for assumed orders 1.5..4 (three resolutions with ratio 4/3 each)
import numpy as np
from math import log
# values of the plan (ms): N=64, 96, 128 of the comparison code (read from the project's own table)
v={64:7.28,96:7.64,128:7.73}
from scipy.optimize import brentq
def order(a,b,c,ha,hb,hc): return brentq(lambda p:(a-b)/(b-c)-(ha**p-hb**p)/(hb**p-hc**p),0.1,12)
p=order(v[64],v[96],v[128],1/64,1/96,1/128)
print('order from the three values',round(p,2))
for q in (1.5,2,2.5,3,p,4):
    r=(1/96)**q/((1/128)**q)
    lim=v[128]+(v[128]-v[96])/(r-1)
    # half of the distance from finest to limit etc
    print('order %.2f: limit %.3f, distance finest-limit %.3f'%(q,lim,lim-v[128]))
