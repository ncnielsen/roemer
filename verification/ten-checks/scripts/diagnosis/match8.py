import json,numpy as np,glob
d=json.load(open(__import__('os').environ['ROOT']+'/scripts/fig8.json'))
import sys
for key,pat in [('zeroshift','*0.5_70_log-zero*'),('eta2','*0.5_20_puncture*'),('eta0','*0.5_12_puncture*eta=0*')]:
    f=glob.glob(__import__('os').environ['ROOT']+'/out/P_'+pat)[0]
    P={}
    for l in open(f):
        if l[0]=='P':
            q=l.split(',');P.setdefault(float(q[1]),[]).append([float(v) for v in q[2:]])
    for i,c in enumerate(d[key]):
        c=np.array(c)[:-1]                       # x=-0.5+n/50
        r=[]
        for t,p in P.items():
            p=np.array(p); y=p[:,1]   # their wave is 1 - A sin, so x = -0.5 is our x = 0
            r.append((np.sqrt(((y-c)**2).mean()),t))
        r.sort(); print(key,i,'paper rms %.4f'%c.std(),'best:',['t=%.1f rms %.5f'%(t,e) for e,t in r[:4]], 'at',{t:'%.4f'%e for e,t in sorted(r,key=lambda q:q[1]) if t in(1,2,4,6,7,14,60)})
