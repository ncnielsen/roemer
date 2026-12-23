import sys,numpy as np
from dd import load
S=dict(T10a=[.05,.01,.09])
for r in sys.argv[1:]:
    d=load(r); at=lambda T:d[abs(d[:,0]-T).argmin(),1:4]
    v=lambda a,b:np.linalg.norm(at(b)-at(a))/(b-a)
    print(r,'dist100 %.4f'%np.linalg.norm(at(100)-S.get(r,.03)),' '.join('v%d-%d %.6f'%(a,a+10,v(a,a+10)) for a in range(20,100,10)))
