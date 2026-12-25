"""Where the magnetic energy outside the star sits, read from the last checkpoints of `magnetised_star::experiment` (one level; 4 ghost cells; the files are not in the repository)."""
import numpy as np

def go(path,nc,h,rs):
    d=np.fromfile(path,'<f8'); print(path.split('/')[-1],'t',d[0]*h*.25,'or step',d[0]); d=d[4:]; n=nc**3
    q=d[5*n:10*n].reshape(nc,nc,nc,5); b=d[10*n:13*n].reshape(nc,nc,nc,3)
    x=(np.arange(nc)+.5-nc/2)*h; X,Y,Z=np.meshgrid(x,x,x,indexing='ij'); r=np.sqrt(X*X+Y*Y+Z*Z)
    g=4; act=np.zeros((nc,)*3,bool); act[g:-g,g:-g,g:-g]=1; edge=x[-g-1]+h/2
    e=(b**2).sum(-1); out=act&(r>rs); w=e*out; dist=edge-np.max([abs(X),abs(Y),abs(Z)],0)
    print(' active half-width',edge,'B2 sum outside/total %.2e'%(w.sum()/(e*act).sum()))
    for a,c in ((0,1),(1,2),(2,3),(3,5),(5,99)):
        s=out&(dist>=a*h)&(dist<c*h); print('   cells %d-%d from the edge: share %.3f'%(a,c,w[s].sum()/w.sum()))
    i=np.unravel_index(w.argmax(),w.shape); print('   strongest at',X[i],Y[i],Z[i],'r %.2f'%r[i],'B %.2e'%e[i]**.5,'rho %.2e'%q[i][0],'v',q[i][1:4])
    top=np.argsort(w.ravel())[::-1][:12]; print('   next',[(round(X.ravel()[k],2),round(Y.ravel()[k],2),round(Z.ravel()[k],2)) for k in top])
    big=[abs(X),abs(Y),abs(Z)]
    m=np.sort(np.stack(big),0); corner=(m[0]>edge-1.5); ed=(m[1]>edge-1.5)&~corner; face=(m[2]>edge-1.5)&~ed&~corner
    print('   within 1.5 of: corners %.2f edges %.2f faces only %.2f'%tuple(w[s].sum()/w.sum() for s in (corner,ed,face)))
import sys; B=sys.argv[1]+'/'
go(B+'blind_h0.25.ckpt',68,.25,6.419); go(B+'blind_h0.20.ckpt',84,.2,6.419); go(B+'A015_h0.20.ckpt',84,.2,7.047)
