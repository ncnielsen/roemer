"""b² on level 1 near the outer boundary (box half-width 1024, h = 32) from the stored planes, against radius and time, and a rough estimate of the
energy there (the plane's mean over |x|_max > 800 times the volume of that shell). python edge_field.py RUN 9,10 RUN.h5 reads RUN_fields_9/*.h5 (z = 0) and RUN_fields_10/*.h5 (y = 0)."""
import h5py,glob,os,sys,numpy as np
base,ks=sys.argv[1],sys.argv[2].split(',')
f=h5py.File(sys.argv[3],'r'); tm,Em=f['magnetic/t'][:],f['magnetic/E_mag'][:]
print('t_end',tm[-1],'E_mag first/last',Em[0],Em[-1])
for k in ks:
    fs=sorted(glob.glob(base+f'_fields_{k}/*.h5'));print('plane',k,len(fs))
    print('   t      max b2 by |x|_max:  [200,400) [400,600) [600,800) [800,928) [928,1024]   where max(edge)   E_est(>800) E_mag')
    for p in fs[::max(1,len(fs)//14)]+[fs[-1]]:
        with h5py.File(p,'r') as g:
            t=float(g.attrs['time']); d=g['level1_box1']; b=np.squeeze(d['b2'][:]); o=d.attrs['origin_xyz'];h=float(d.attrs['spacing'])
            c=-1024+h*np.arange(b.shape[0]); X,Y=np.meshgrid(c,c); m=np.maximum(abs(X),abs(Y))
            r=[np.nanmax(b[(m>=a)&(m<e)]) for a,e in((200,400),(400,600),(600,800),(800,928),(928,1025))]
            q=m>=800; i=np.nanargmax(np.where(q,b,-1)); sh=(2048**3-1600**3)
            print('%8.1f '%t,' '.join('%.2e'%x for x in r),' (%d,%d) '%(X.flat[i],Y.flat[i]),'%.2e'%(0.5*np.nanmean(b[q])*sh),'%.2e'%np.interp(t,tm,Em))
