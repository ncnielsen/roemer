import numpy as np,fluxes
for k in(1,2,3,4,5,6,7,8):
    t,lev,w,z,x,y,zz=fluxes.load('o020',k); i=(slice(None),)+(slice(4,34),)*3; rho,p=w[0][i],w[4][i]
    f=(rho>1.0001e-13)&(p<1e-16); tot=0;s=[]
    for l in range(4):
        m=lev==l; frac=f[m].mean(); s.append('%.3f'%frac); tot+=frac*f[m].size*2*20/2**(3-l)
    print(int(t),s,'per unit of time %.2e'%tot,flush=True)
