"""The stored curves of check 9 against the one-dimensional model with and without the zone where the coupling is switched off."""
import numpy as np
from zone_spin import run, exact
T=[3.2,6.4,9.6,16.0,22.4,28.8,35.2,40.0,48.0,60.8,80.0,99.2]
for f,a,h,zone,r0 in (('a00_h010',0.,.1,(1.5,1.9),1.1),('a05_h010',.5,.1,(1.3,1.7),1.05),('a05_h0067',.5,1/15,(1.3,1.7),1.05)):
    d=np.genfromtxt(f'check9_{f}.csv',delimiter=',',names=True); ex=exact(a)
    m=np.array([np.interp(t,d['t'],d['phi']) for t in T])/1e-3; M=np.array([np.interp(t,d['t'],d['mass']) for t in T])
    withz=ex*(1+np.array(run(a,h,zone,r0,times=T))/100); none=ex*(1+np.array(run(a,h/2,None,r0,times=T))/100)
    print(f'== {f}: t; run; run with the hole\'s mass taken out (x M^2); model without zone; model with zone; the run against each, per cent of the settled value')
    for i,t in enumerate(T): print('  %5.1f  %.5f %.5f | %.5f %.5f | %+.2f %+.2f'%(t,m[i],m[i]*M[i]**2,none[i],withz[i],100*(m[i]*M[i]**2-none[i])/ex,100*(m[i]*M[i]**2-withz[i])/ex))
