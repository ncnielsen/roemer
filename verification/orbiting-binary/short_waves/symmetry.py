import h5py,re,sys,numpy as np
from band import spec
f=h5py.File(sys.argv[1]); g=f[sys.argv[2]]; t=g['t'][:]
for w in sys.argv[3:]:
  a,b=map(float,w.split(','))
  for lo,hi in ((1.0,1.2),(2.0,2.25)):
    tot={}
    for k in g:
        m=re.fullmatch(r'alpha_l(\d+)m(\d+)_(re|im)',k)
        if not m or int(m[1])<6: continue
        om,P=spec(t,g[k][:][:,None],a,b); q=(int(m[1]),int(m[2])); tot[q]=tot.get(q,0)+P[(om>=lo)&(om<hi)].sum()
    s=sorted(tot.items(),key=lambda x:-x[1]); S=sum(tot.values())
    print(a,b,lo,hi,'total %.1e'%np.sqrt(S),' '.join('%s:%.2f'%(k,v/S) for k,v in s[:10]),'| odd l+m %.3f'%(sum(v for k,v in s if (k[0]+k[1])%2)/S),'odd m %.3f'%(sum(v for k,v in s if k[1]%2)/S),'m=0,4,8 %.3f'%(sum(v for k,v in s if k[1]%4==0)/S))
