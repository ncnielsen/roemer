# decided before the run (24 Dec 2026): the cause is confirmed if the old record's energy, reweighted with the angular metric measured on r = 10
# (each step of E_rad times 1/gtt^2), gives 0.15's 1.13296e-4 within 1 %, and the spacetime is unchanged (tracks, horizon equal to the last bit)
import h5py,numpy as np,glob
B='/home/ncn/runs/'
O=h5py.File('/home/ncn/git/new_checks_016/benchmarks/results/black_holes/head_on_gpu.h5'); N=h5py.File(B+'card015src/target/release-regression/1798113417/headon/head_on_gpu.h5'); M=h5py.File(B+'headon_metric/head_on_metric.h5')
for n,a,b in (('0.15 against old',N,O),('metric run against 0.15',M,N)):
    for s in ('track','horizon','psi4'):
        k=[x for x in a[s] if x in b[s]]; d=max((np.nanmax(abs(a[s][x][:]-b[s][x][:])) for x in k if len(a[s][x])==len(b[s][x]) and len(a[s][x])),default=None); print(n,s,'largest difference',d)
W=[k for k in M if 'cce' in k][0]; g=M[W]; T=g['t'][:]; c=lambda k:g[k+'_re'][:]
tr=(c('gxx_l0m0')+c('gyy_l0m0')+c('gzz_l0m0'))/np.sqrt(4*np.pi); D=(c('gzz_l2m0')-(c('gxx_l2m0')+c('gyy_l2m0'))/2)/np.sqrt(4*np.pi/5); gtt=(tr-D)/3
t=O['psi4']['t'][:]; E=O['psi4']['E_rad'][:]; En=N['psi4']['E_rad'][:]; G=np.interp(t,T,gtt)
r=N['psi4']['abs_psi4_20'][:]/O['psi4']['abs_psi4_20'][:]
for i in range(0,len(t),4): print('t %.1f gtt %.5f grr-gtt %.5f 1/gtt %.5f psi new/old %.5f'%(t[i],G[i],np.interp(t[i],T,D),1/G[i],r[i]))
P=np.sum(np.diff(E)/((G[1:]+G[:-1])/2)**2)+E[0]/G[0]**2
i=np.argmin(abs(t-20)); print('old',E[i],'reweighted',P,'0.15',En[i],'apart %.3f %%'%(100*(P/En[i]-1)), 'isotropic (1.05)^4 =',1.05**4)
print('CONFIRMED' if abs(P/En[i]-1)<0.01 else 'NOT CONFIRMED')
