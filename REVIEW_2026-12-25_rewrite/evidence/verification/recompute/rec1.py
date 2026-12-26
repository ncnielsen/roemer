import csv,h5py,numpy as np,glob,os
R='<REPO>/'
# row 9: exact damping rates of the constraint-propagation system: s^2 + kappa s + w^2 = 0 ?  recompute exact and error
r=list(csv.DictReader(l for l in open(R+'verification/ten-checks/results/gh_damping.csv') if not l.startswith("#"))); w=0
for x in r:
    k,om=float(x['kappa']),float(x['omega']); s=complex(float(x['Re_s']),float(x['Im_s'])); e=complex(float(x['exact_Re']),float(x['exact_Im']))
    roots=np.roots([1,k,om*om]); rr=min(abs(roots-e))/abs(e) if e else abs(roots-e).min()
    err=abs(s-e)/abs(e) if e else abs(s); w=max(w,err)
    print('row9',x['kappa'],x['omega'],x['perturbed'],x['constraint'],'s=%.6f%+.6fi'%(s.real,s.imag),'exact vs roots of s^2+ks+w^2: %.1e'%rr,'err %.2e stored %s'%(err,x['error_of_s']))
print('largest relative error',w)
# pcut
for n in ('coarse','medium'):
    with h5py.File(R+'verification/frontier-bns/results/emag_pcut004/emag_star_%s_pcut004.h5'%n) as f:
        t=f['magnetic/t'][:];e=f['magnetic/E_mag'][:]; print('pcut',n,'t_end',t[-1],'loss at 507',1-np.interp(507,t,e)/e[0], 'mean',np.mean(1-e[abs(t-507)<=50.8]/e[0]))
# fig S2
rows=[l.strip().split(',') for l in open(R+'verification/scalar-induced-gw/reference/fig_s2.csv') if l.strip() and not l.startswith('#')]
print(rows[0]); d=rows[1:]
print(len(d), d[:2])
D={}
for a,c,k,o in d: D[(a,c,round(float(k),3))]=float(o)
for a in ('1e-6','1e-3'):
    n={c:D[(a,c,1.15)] for c in ('N256','N512','N1024') if (a,c,1.15) in D}; pk={c:max((v,k) for (aa,cc,k),v in D.items() if aa==a and cc==c and k<3) for c in ('N256','N512','N1024')}
    print(a,n,'spread 256/1024-1 = %.4f'%(n['N256']/n['N1024']-1),'peaks (height, k/k*)',pk)
print('new runs: 2.539/2.591-1=%.4f  2.209/2.316-1=%.4f ; old 2.572/2.853-1=%.4f 2.239/2.490-1=%.4f'%(2.539/2.591-1,2.209/2.316-1,2.572/2.853-1,2.239/2.490-1))
