import numpy as np
for g in ('low','medium','high'):
    d=np.genfromtxt(g+'.csv',delimiter=',',names=True); t=d['t']; s=(d['x']+16)*0.8+(d['y']+12)*0.6   # way along the direction of motion
    # speed over windows
    print('==',g)
    w=[]
    for a,b in ((20,40),(40,60),(60,90),(90,130),(130,180),(180,240),(240,310),(310,384)):
        m=(t>=a-1)&(t<=b+1); c=np.polyfit(t[m],s[m],1); w.append((t[m].mean(),0.1-c[0])); 
    w=np.array(w); print('   mean time, missing speed (0.1 - v):',' '.join(f'{x:.0f}:{y:.5f}' for x,y in w))
    p=np.polyfit(np.log(w[2:,0]),np.log(w[2:,1]),1); print('   power of time of the missing speed from t = 75 on: %.3f'%p[0])
    # whole path: s = 0.1 t - 2 c sqrt(t) + s0
    m=t>=60; A=np.c_[np.ones(m.sum()),t[m],np.sqrt(t[m])]; k,res,_,_=np.linalg.lstsq(A,s[m],rcond=None); print('   fit s = s0 + v t - 2 c sqrt t: v = %.5f, c = %.4f, rms of the rest %.2e'%(k[1],-k[2]/2,np.sqrt(np.mean((A@k-s[m])**2))))
    A=np.c_[np.ones(m.sum()),t[m]]; k2,_,_,_=np.linalg.lstsq(A,s[m],rcond=None); print('   fit with a constant speed: v = %.5f, rms of the rest %.2e'%(k2[1],np.sqrt(np.mean((A@k2-s[m])**2))))
