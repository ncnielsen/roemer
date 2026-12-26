# P2b: exact backgrounds in Kerr-Schild coordinates (own jets, mpmath) and the characteristic speeds of the modified gauge.
import numpy as np, mpmath as mp
from p2_check import run,row,symm,rand_metric,PAIRS
mp.mp.dps=50
def ks(x,M,s):  # x=(t,x,y,z), spin s along z
    X,Y,Z=x[1:]; R2=X*X+Y*Y+Z*Z-s*s; r=mp.sqrt((R2+mp.sqrt(R2*R2+4*s*s*Z*Z))/2)
    H=M*r**3/(r**4+s*s*Z*Z); l=[mp.mpf(1),(r*X+s*Y)/(r*r+s*s),(r*Y-s*X)/(r*r+s*s),Z/r]
    g=mp.matrix(4,4); e=[-1,1,1,1]
    for a in range(4):
        for b in range(4): g[a,b]=2*H*l[a]*l[b]+(e[a] if a==b else 0)
    return g,r
h=mp.mpf(10)**-14
def sh(x,c,s): y=list(x); y[c]+=s; return y
def jet(f,x):
    n=lambda m: np.array(m.tolist(),dtype=float) if isinstance(m,mp.matrix) else float(m)
    f0=f(x); d=[]; dd=np.zeros((4,4)+np.shape(n(f0)))
    for c in range(4): d.append(n((f(sh(x,c,h))-f(sh(x,c,-h)))/(2*h)))
    for c in range(4):
        for e in range(c,4):
            if c==e: v=(f(sh(x,c,h))-2*f0+f(sh(x,c,-h)))/h**2
            else: v=(f(sh(sh(x,c,h),e,h))-f(sh(sh(x,c,h),e,-h))-f(sh(sh(x,c,-h),e,h))+f(sh(sh(x,c,-h),e,-h)))/(4*h*h)
            dd[c,e]=n(v); dd[e,c]=n(v)
    return n(f0),np.array(d),dd
M=mp.mpf(1); rng=np.random.default_rng(3); rows=[]; ex=[]
for s in (0,mp.mpf('0.3'),mp.mpf('0.9'),mp.mpf('0.99')):
    for k in range(25):
        rr=rng.uniform(1.2,6); u=rng.normal(size=3); u/=np.linalg.norm(u); x=[mp.mpf(0)]+[mp.mpf(float(v)) for v in rr*u]
        g,dg,dd=jet(lambda y: ks(y,M,s)[0],x); r=ks(x,M,s)[1]; c=s*x[3]/r if s else mp.mpf(0)  # s cos(theta), cos=z/r
        G=48*M**2*(r**2-c**2)*((r**2+c**2)**2-16*r**2*c**2)/(r**2+c**2)**6
        rows.append(row(np.zeros(6),g,dg,dd,np.zeros(4),np.zeros((4,4)),np.zeros(4),np.zeros((4,4)))); ex.append((float(s),float(G)))
out=run(rows,'p2b'); err={}
for (s,G),o in zip(ex,out): err.setdefault(s,[]).append((abs(o[15]/G-1) if abs(G)>1e-3 else 0, abs(o[16])))
for s,e in err.items(): print('Gauss-Bonnet scalar on Kerr-Schild, a = %.2f, 25 points 1.2-6M: worst |code/exact - 1| = %.1e, Ricci scalar %.1e'%(s,max(v[0] for v in e),max(v[1] for v in e)))
# decoupled static scalar: phi'' from the scalar equation on Schwarzschild must vanish to O(lambda^3) for the closed form
for lam in (1e-3,1e-4):
    rows=[]; sc=[]
    for k in range(20):
        rr=rng.uniform(1.6,8); u=rng.normal(size=3); u/=np.linalg.norm(u); x=[mp.mpf(0)]+[mp.mpf(float(v)) for v in rr*u]
        g,dg,dd=jet(lambda y: ks(y,M,0)[0],x); L=mp.mpf(lam)
        f=lambda y: (lambda r: 2*L/(M*r)*(1+M/r+4*M*M/(3*r*r)))(mp.sqrt(y[1]**2+y[2]**2+y[3]**2))
        p,dp,ddp=jet(f,x)
        # gauge source that keeps the coordinates: H_c = -gt^ab G_cab (C = 0), its gradient by differences of the exact metric
        def Hs(y):
            gg=ks(y,M,0)[0]; gi=gg**-1; N=1/mp.sqrt(-gi[0,0]); nu=[-N*gi[0,a] for a in range(4)]
            dgg=[(ks(sh(y,c,h),M,0)[0]-ks(sh(y,c,-h),M,0)[0])/(2*h) for c in range(4)]
            m=mp.matrix(4,1)
            for c in range(4): m[c]=-sum((gi[a,b]-mp.mpf('0.2')*nu[a]*nu[b])*(dgg[a][c,b]+dgg[b][c,a]-dgg[c][a,b])/2 for a in range(4) for b in range(4))
            return m
        hh=np.array([float(v) for v in Hs(x)]); H2=mp.mpf(10)**-9
        dh=np.array([[float(v) for v in (Hs(sh(x,c,H2))-Hs(sh(x,c,-H2)))/(2*H2)] for c in range(4)])
        dd0=dd.copy(); rows.append(row(np.array([0.2,0.4,-1,0,lam,0]),g,dg,dd0,dp,ddp,hh,dh)); sc.append(lam*48/rr**6)
    o=run(rows,'p2c'); print('lambda = %g: static closed form on Schwarzschild: worst |d_t^2 phi|/(lambda GB) = %.1e, worst |d_t^2 g| = %.1e (= %.2g lambda^2), |C| %.1e'%(lam,max(abs(o[:,10])/np.array(sc)),np.abs(o[:,:10]).max(),np.abs(o[:,:10]).max()/lam**2,np.abs(o[:,11:15]).max()))
# characteristic speeds at frozen coefficients, b' = 0: linear response of d_t^2 u to d_i d_t u and d_i d_j u
g=rand_metric(rng,0.5); At,Ah=0.2,0.4; par=np.array([At,Ah,0,0,0,0]); nv=np.array([0.36,-0.48,0.8])
Z=np.zeros
base=row(par,g,Z((4,4,4)),Z((4,4,4,4)),Z(4),Z((4,4)),Z(4),Z((4,4)))
rows=[]
for kind in range(2):
    for c in range(11):
        dd=Z((4,4,4,4)); ddp=Z((4,4)); m=Z((4,4))
        if c<10: a,b=PAIRS[c]; m[a,b]=m[b,a]=1
        for i in range(3):
            if kind==0:
                if c<10: dd[0,i+1]=dd[i+1,0]=nv[i]*m
                else: ddp[0,i+1]=ddp[i+1,0]=nv[i]
            else:
                for j in range(3):
                    if c<10: dd[i+1,j+1]=nv[i]*nv[j]*m
                    else: ddp[i+1,j+1]=nv[i]*nv[j]
        rows.append(row(par,g,Z((4,4,4)),dd,Z(4),ddp,Z(4),Z((4,4))))
o=run(rows,'p2d')[:,:11]; Aq=o[:11].T; Bq=o[11:].T
S=np.block([[Z((11,11)),np.eye(11)],[Bq,Aq]]); ev=np.sort(np.linalg.eigvals(S).real); im=np.abs(np.linalg.eigvals(S).imag).max()
gi=np.linalg.inv(g); N=1/np.sqrt(-gi[0,0]); bu=gi[0,1:]*N*N; gup=np.linalg.inv(g[1:,1:]); w=N*np.sqrt(nv@gup@nv); b=bu@nv
exp=[]
for A_,mult in ((0,3),(At,4),(Ah,4)):
    for sg in (-1,1):
        # (g^ab - A n^a n^b) xi xi = 0 with xi = (-s? ...): (1+A)(s - b)^2 = w^2 for u(x.n + s t)
        exp+= [b+sg*w/np.sqrt(1+A_)]*mult
print('speeds s of u(n.x + s t): largest |code - expected| = %.1e (3 + 4 + 4 modes each way on the cones of g, g~, g^), largest imaginary part %.1e'%(np.abs(ev-np.sort(exp)).max(),im))
# strong hyperbolicity: a complete set of eigenvectors
_,V=np.linalg.eig(S); print('condition number of the eigenvectors: %.3g (finite: strongly hyperbolic); with a~ = a^ = 0: '%np.linalg.cond(V),end='')
rows2=[r.copy() for r in rows]
for r in rows2: r[0]=0; r[1]=0
o=run(rows2,'p2e')[:,:11]; S=np.block([[Z((11,11)),np.eye(11)],[o[11:].T,o[:11].T]]); _,V=np.linalg.eig(S); print('%.3g'%np.linalg.cond(V))
