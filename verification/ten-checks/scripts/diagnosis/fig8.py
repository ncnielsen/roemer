import numpy as np, eps, json
f={'eta2':'2011sep4_10.eps','eta0':'2011sep4_11.eps','zeroshift':'2011sep4_12.eps','harmonic':'2011sep4_13.eps'}
lt={'LT0':0,'LT1':'a(4)','LT2':'b(6)','LT3':'c(14)'}
out={}
for n,g in f.items():
    c,_=eps.curves(g); c=[q for q in c if len(q[1])==51]
    p=np.array(c[0][1]); x=-0.5+(p[:,0]-893)/(6877-893)
    ex=(1-0.1*np.sin(2*np.pi*x))**(-1/3)-1
    s=np.polyfit(p[:,1],ex,1); r=np.polyval(s,p[:,1])-ex
    print(n,'scale',s,'resid',abs(r).max())
    for l,q in c:
        y=np.polyval(s,np.array(q)[:,1]); k=np.exp(-2j*np.pi*x[:-1])
        F=(y[:-1]*k).mean()*2
        print('  ',l,'mean %.4f min %.4f max %.4f  sin %.4f cos %.4f |F2| %.4f'%(y[:-1].mean(),y.min(),y.max(),-F.imag,F.real,abs((y[:-1]*k*k).mean()*2)))
        out.setdefault(n,[]).append(y.tolist())
json.dump(out,open('fig8.json','w'))
