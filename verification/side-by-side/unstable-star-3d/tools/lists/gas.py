import numpy as np,fluxes
for run in('o020','m020'):
  for k in range(0,9):
    try: t,lev,w,z,x,y,zz=fluxes.load(run,k)
    except Exception as e: print(run,k,e); continue
    i=(slice(None),)+(slice(4,34),)*3; w=w[(slice(None),)+i];chi=z[0][i]; g=[z[1+a][i]/chi for a in range(6)]
    h=.2*2.**(lev.max()-lev)[:,None,None,None]; u=w[1:4]; W=np.sqrt(1+sum(g[fluxes.sy(a,b)]*u[a]*u[b] for a in range(3) for b in range(3))); rho,p=w[0],w[4]
    D=rho*W*chi**-1.5*h**3*2; n=rho.size; f=rho>1.0001e-13; c=rho<1e-6
    K=np.where(rho>0,p/rho**2,0); 
    top=rho>.3*rho.max()
    print(run,int(t),'atm %.3f'%(1-f.mean()),'| 1e-13<rho and p<1e-16: %.3f'%((f&(p<1e-16)).mean()),'finest %.3f'%((f&(p<1e-16))[lev==3].mean()),'| rho<1e-6, above floor: %.3f'%((f&c).mean()),'mass %.1e'%(D[c].sum()/D.sum()),'rho<1e-9 mass %.1e'%(D[rho<1e-9].sum()/D.sum()),'| K core %.1f all %.1f'%((K*D)[top].sum()/D[top].sum(),(K*D)[~c].sum()/D[~c].sum()),'| mass %.5f r>12 %.2e'%(D.sum(),D[lev<3].sum()/D.sum()))
