from waves_common import *
from teukolsky import f_out
def f_series(l,w,R,n=14):
    lam=(l-1)*(l+2);a=[1+0j];s=1+0j;last=1e9
    for k in range(n):
        a.append(((k*k-3*k-lam)*a[k]-2*M*(k-2)*(k-4)*(a[k-1] if k else 0))/(2j*w*(k+1)))
        t=a[-1]*R**-(k+1)
        if k>4 and abs(t)>last:break
        s+=t;last=abs(t) or last
    return s
for w in (.1,.2,.5):
    q=np.array([A(30.)]);print('series vs ODE',w,*['%.1e'%abs(f_series(l,w,q[0])-f_out(l,w,M,q)[0]) for l in (2,3,4)])
T,d=load(R+'binary_r1f.h5');N=1024
def cubic(x,q):
    i=np.clip(np.floor(q).astype(int),1,len(x)-3);s=q-i
    return x[i-1]*(-s*(s-1)*(s-2)/6)+x[i]*((s+1)*(s-1)*(s-2)/2)+x[i+1]*(-(s+1)*s*(s-2)/2)+x[i+2]*((s+1)*s*(s-1)/6)
spec={};w=2*np.pi*np.fft.fftfreq(N,1.)
def lowcut(m): return .09
for l,m in modes:
    x=A(50)*d[50,l,m]/(1+M/100)**4*(1-2*M/A(50));x=x*np.clip((251-T)/15,0,1);y=np.zeros(N,complex);y[200:200+len(x)]=x
    F=np.fft.fft(y);F[(abs(w)<.09)|(abs(w)>1.2)]=0;spec[l,m]=F
# the burst: u<40 of the record removed for 'noburst'
C={}
def tf(l,r):
    if (l,r) not in C:
        Q=A(r);C[l,r]=np.array([0 if abs(x)<.09 or abs(x)>1.2 else f_series(l,-x,Q)/(1-2*M/Q)*(1+M/2/r)**4*np.exp(-1j*x*star(r)) for x in w])
    return C[l,r]
def series(l,m,r,dt,damp=0.,infinity=False):
    k=round(1/dt);G=np.zeros(N*k,complex);F=spec[l,m] if infinity else spec[l,m]*tf(l,r)*np.exp(-damp*(w/.5)**6)
    G[:N//2]=F[:N//2];G[-N//2:]=F[-N//2:];return np.fft.ifft(G)*k
def run(dt,rr,damp={},orders=(1,2),w0=.0659,interp=cubic,vec=True):
    X={k:series(*k,0,dt,infinity=True) for k in modes};tr=EJ(X,dt,w0)
    D={(r,l,m):series(l,m,r,dt,damp.get(r,0))/(1 if vec else (1+M/2/r)**4) for r in rr for l,m in modes};out=[]
    pc=lambda a:'%+.1f/%+.1f'%(100*(a[0]/tr[0]-1),100*(a[1]/tr[1]-1))
    for r in rr:
        fix=(1+M/2/r)**-4 if vec else 1
        out.append(('r%d raw'%r,pc(EJ({k:D[(r,)+k] for k in modes},dt,w0)),*sum([['formula o%d'%o,pc(EJ({(l,m):nak(D[r,l,m]*fix,r,l,dt,w0,o) for l,m in modes},dt,w0))] for o in (1,2)],[])))
    for o in orders:
        V=np.vander([1/A(r) for r in rr],o+1,increasing=True);u=np.arange(100,N-260,dt)
        X={(l,m):np.linalg.lstsq(V,np.array([interp(D[r,l,m],(u+star(r))/dt) for r in rr]),rcond=None)[0][0] for l,m in modes}
        out.append(('poly o%d'%o,pc(EJ(X,dt,w0))))
    return tr,out
def fourier(x,q):
    n=len(x);f=np.fft.fft(x);k=np.fft.fftfreq(n)*2*np.pi;s=q[0];g=np.fft.ifft(f*np.exp(1j*k*s));return g[:len(q)]
if __name__=='__main__':
    P=lambda t,o:(print(t),[print('   ',*x) for x in o])
    for dt in (1.,1/3):
        tr,o=run(dt,(30,40,50));P('R1 radii, dt %.2f, truth %.5f %.4f (errors in %% E/J)'%(dt,*tr),o)
    P('dt 1, Fourier shift',run(1.,(30,40,50),interp=fourier)[1][3:])
    P('dt 1/3, true vectors',run(1/3,(30,40,50),vec=False)[1][3:])
    P('dt 1/3, grid damping (0.5 % E at 50, 0.2 % at 40)',run(1/3,(30,40,50),{50:.0025,40:.001})[1])
    for rr in ((30,35,40,50,60,70),(50,60,80,100),(100,120,150,200)):
        for dt in (1.,1/3): P('%s dt %.2f'%(rr,dt),run(dt,rr,orders=(1,2,3))[1])
