# fine spectrum of the l = 6..12 modes of a cce_worldtube record: strongest lines
import h5py,numpy as np,sys
f=h5py.File('/home/ncn/runs/ccegate/long/binary_r1_cce_long.h5')
g0=f['cce_worldtube_6']; ks=[k for k in g0 if k!='t']; print(sorted({k.split('_l')[0] for k in ks}))
import re
for w,r in (('6',30),('7',50)):
  g=f['cce_worldtube_'+w]; t=g['t'][:]; dt=t[1]-t[0]
  for a,b in ((60,140),(220,320)):
    s=(t>=a)&(t<=b); win=np.hanning(s.sum()); om=2*np.pi*np.fft.rfftfreq(4*s.sum(),dt)
    for fn in ('gxx','gxy','alpha','bx','dt_gxx'):
      P=0
      for k in ks:
        m=re.match(r'(.+)_l(\d+)m(\d+)_(re|im)',k)
        if not m or m[1]!=fn or not 6<=int(m[2])<=12: continue
        x=g[k][:][s]; P=P+abs(np.fft.rfft((x-np.polyval(np.polyfit(t[s],x,2),t[s]))*win,4*s.sum()))**2
      if np.ndim(P)==0: continue
      j=(om>.5)&(om<3.6); o=om[j]; p=np.sqrt(P[j]); p/=p.max()
      pk=[i for i in range(1,len(p)-1) if p[i]>p[i-1] and p[i]>p[i+1] and p[i]>.15]
      print(r,(a,b),fn,' '.join('%.2f:%.2f'%(o[i],p[i]) for i in pk))
