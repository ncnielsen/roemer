"""Lapse near the outer edge and at the centre, and the central density, for the rules tried: change against the start in per cent."""
import numpy as np, os, sys
h,m=1.0,24; x=(np.arange(m)+.5)*h; X,Y,Z=np.meshgrid(x,x,x,indexing='ij'); R=np.sqrt(X**2+Y**2+Z**2)
def snaps(f):
    a=np.fromfile(f); n=1+8*m**3; return [(b[0],b[1:].reshape(m,m,m,8)) for b in a[:len(a)//n*n].reshape(-1,n)]
print('rule      t     lapse at r = 22   lapse at centre   density at centre   chi at r = 22')
for b in ('1','1.5','2','3','none'):
    f=f'bc_{b}.snap'
    if not os.path.exists(f): continue
    s=snaps(f); s0=s[0][1]; w=(R>21.5)&(R<22.5)
    for t,q in s[1:]: print('%-8s %4.0f   %+8.3f %%       %+8.3f %%       %+8.3f %%        %+8.3f %%'%(b,t,100*(q[w][:,5].mean()/s0[w][:,5].mean()-1),100*(q[0,0,0,5]/s0[0,0,0,5]-1),100*(q[0,0,0,0]/s0[0,0,0,0]-1),100*(q[w][:,6].mean()/s0[w][:,6].mean()-1)))
def tab(b):
    a=np.loadtxt(f'bc_{b}.txt'); return a
print('\nmeans over windows: central density and lapse, change against the start in per cent')
for b in ('1','1.5','2','3','none'):
    if not os.path.exists(f'bc_{b}.txt'): continue
    a=tab(b); print('%-6s'%b,'  '.join('%d-%d: %+.2f %+.2f'%(u,v,100*(a[(a[:,0]>=u)&(a[:,0]<v)][:,1].mean()/a[0,1]-1),100*(a[(a[:,0]>=u)&(a[:,0]<v)][:,2].mean()/a[0,2]-1)) for u,v in ((0,100),(100,200),(200,300),(300,401)) if a[-1,0]>=v-1))
