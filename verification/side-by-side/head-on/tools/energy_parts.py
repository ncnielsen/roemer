"""Energy of both runs by l and by frequency, same steps as soft-checks/tools/headon_energy.py: energy_parts.py OURS.h5 THEIRS.h5 (from waves.py --out)"""
import os,sys,h5py,numpy as np
P=5.39e-4
R0=[25,30,35,40,45]
def parts(path,cuts=(0,.6,.9,1.2,99),radii=R0,n=None,w0=.1):
    s=h5py.File(path)['waves']; t=s['t'][:]
    R=np.array([r*(1+1/(2*r))**2 for r in radii]); rs=R+2*np.log(R/2-1); dt=t[1]-t[0]
    u=np.arange(20,t[-1]-rs[-1],dt); ramp=lambda x:.5*(1-np.cos(np.pi*np.clip(x/10,0,1))); win=ramp(u-u[0])*ramp(u[-1]-u)
    out={}
    for l in (2,4):
        p=np.array([np.interp(u,t-x,a*s[f'r{r}_l{l}m0_re'][:]) for r,a,x in zip(radii,R,rs)])
        q={'inf':np.linalg.lstsq(np.vander(1/R,2,increasing=True),p,rcond=None)[0][0]}
        q.update({r:p[i] for i,r in enumerate(radii)})
        for k,y in q.items():
            N=4*len(y); w=abs(2*np.pi*np.fft.fftfreq(N,dt)); F=abs(np.fft.fft(y*win,N)/np.maximum(w,w0))**2
            E=F*dt/(16*np.pi)/N/P
            # the whole padded time (a little more than the tool's, which stops at the record's end)
            out[l,k]=[E.sum()]+[E[(w>=a)&(w<b)].sum() for a,b in zip(cuts[:-1],cuts[1:])]
    return out
a=parts(sys.argv[1]); b=parts(sys.argv[2])
print('share of the published energy: all, then omega <0.6, 0.6-0.9, 0.9-1.2, >1.2   (ours | theirs)')
for k in a: print(k,' '.join('%.4f'%x for x in a[k]),'|',' '.join('%.4f'%x for x in b[k]))
