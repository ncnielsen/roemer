# Independent reference: everything from a random 4-metric g_ab(t,x), a scalar phi(t,x), a vector potential A_a(t,x).
# Nothing here is taken from the code under review: n^a, K = -div n, F = dA, T_ab, box, div F come from their 4D definitions.
import sys, random
sys.path.insert(0, sys.argv[1])
from mpmath import mp, mpf, matrix, sqrt, pi, det, nstr
mp.dps = 50
H = mpf(10)**-12
O = [mpf(0)]*4
IJ = [(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)]
def rnd(r,s): return mpf(r.randint(-10**6,10**6))/10**6*mpf(s)
class Quad:
    def __init__(s,r,c0,a):
        s.c0=mpf(c0)+rnd(r,a); s.c=[rnd(r,a) for _ in range(4)]; s.q=[[rnd(r,a) for _ in range(4)] for _ in range(4)]
    def __call__(s,X):
        v=s.c0
        for a in range(4):
            v+=s.c[a]*X[a]
            for b in range(4): v+=s.q[a][b]*X[a]*X[b]/2
        return v
def sh(X,a,h):
    Y=list(X); Y[a]=Y[a]+h; return Y
def d(f,X,a):
    p,m=f(sh(X,a,H)),f(sh(X,a,-H))
    if isinstance(p,list): return [(u-v)/(2*H) for u,v in zip(p,m)]
    return (p-m)/(2*H)
def perm(i,j,k): return (i-j)*(j-k)*(k-i)//2 if len({i,j,k})==3 else 0
# sign of [ijk] for 0,1,2: (0-1)(1-2)(2-0)/2 = 1
class Geo:
    def __init__(s,r):
        s.al=Quad(r,0.9,0.3); s.be=[Quad(r,0,0.4) for _ in range(3)]
        s.ga={ij:Quad(r,1.3 if ij[0]==ij[1] else 0,0.25) for ij in IJ}
    def g4(s,X):
        a=s.al(X); b=[f(X) for f in s.be]; g=[[s.ga[(min(i,j),max(i,j))](X) for j in range(3)] for i in range(3)]
        bl=[sum(g[i][j]*b[j] for j in range(3)) for i in range(3)]
        G=matrix(4,4); G[0,0]=-a*a+sum(bl[i]*b[i] for i in range(3))
        for i in range(3):
            G[0,i+1]=G[i+1,0]=bl[i]
            for j in range(3): G[i+1,j+1]=g[i][j]
        return G
    def gi(s,X): return s.g4(X)**-1
    def sq(s,X): return sqrt(-det(s.g4(X)))
    def nup(s,X):
        gi=s.gi(X); a=1/sqrt(-gi[0,0]); return [-a*gi[c,0] for c in range(4)]
    def div(s,V,X): return sum(d(lambda Y:s.sq(Y)*V(Y)[a],X,a) for a in range(4))/s.sq(X)
    def g3i(s,X):
        G=s.g4(X); m=matrix(3,3)
        for i in range(3):
            for j in range(3): m[i,j]=G[i+1,j+1]
        return m**-1, sqrt(det(m))
def proj(geo,T,X):
    n=geo.nup(X); g3,_=geo.g3i(X)
    rho=sum(T[a][b]*n[a]*n[b] for a in range(4) for b in range(4))
    si=[-sum(T[i+1][b]*n[b] for b in range(4)) for i in range(3)]
    sij=[T[i+1][j+1] for (i,j) in IJ]
    s=sum(g3[i,j]*T[i+1][j+1] for i in range(3) for j in range(3))
    return [rho]+si+sij+[s]
out=open(sys.argv[2],'w')
def put(k,v): out.write(k+' '+' '.join(nstr(mpf(x),25) for x in v)+'\n')
ncase=int(sys.argv[3])
for c in range(ncase):
    r=random.Random(1000+c); geo=Geo(r); X=O; al=geo.al(X); be=[f(X) for f in geo.be]; g3,sg=geo.g3i(X); gi=geo.gi(X); G=geo.g4(X); n=geo.nup(X)
    assert abs(1/sqrt(-gi[0,0])-al)<mpf(10)**-40
    K=-geo.div(geo.nup,X)
    put('case',[c])
    put('geo',[al]+be+[geo.ga[ij](X) for ij in IJ]+[K]+[d(geo.al,X,k+1) for k in range(3)]+[d(geo.be[i],X,k+1) for k in range(3) for i in range(3)]+[d(geo.ga[ij],X,k+1) for k in range(3) for ij in IJ])
    # scalar, two real parts
    ph=[Quad(r,0.2,0.15),Quad(r,-0.1,0.15)]; lam=mpf(3)/2; sig=mpf(6)/10
    pi_=[(lambda Y,f=f:sum(geo.nup(Y)[a]*d(f,Y,a) for a in range(4))) for f in ph]
    psi=[(lambda Y,f=f:[d(f,Y,i+1) for i in range(3)]) for f in ph]
    box=[geo.div(lambda Y,f=f:[sum(geo.gi(Y)[a,b]*d(f,Y,b) for b in range(4)) for a in range(4)],X) for f in ph]
    vals=[f(X) for f in ph]+[p(X) for p in pi_]+psi[0](X)+psi[1](X)
    ders=[d(f,X,k+1) for f in ph for k in range(3)]+[d(p,X,k+1) for p in pi_ for k in range(3)]
    for q in psi:
        t=[d(q,X,k+1) for k in range(3)]
        ders+=[t[k][i] for i in range(3) for k in range(3)]
    put('cs.f',vals); put('cs.d',ders); put('cs.par',[lam,sig])
    pots={'mini':lambda s:s,'self':lambda s:s+lam*s*s/2,'soli':lambda s:s*(1-2*s/sig**2)**2}
    dt=[d(f,X,0) for f in ph]; dp=[d(p,X,0) for p in pi_]; dq=[d(q,X,0) for q in psi]
    def Tsc(parts,V):
        D=[[d(ph[q],X,a) for a in range(4)] for q in parts]
        L=sum(gi[a,b]*v[a]*v[b] for v in D for a in range(4) for b in range(4))+V
        return [[sum(v[a]*v[b] for v in D)-G[a,b]*L/2 for b in range(4)] for a in range(4)]
    s0=sum(f(X)**2 for f in ph)
    for nme,V in pots.items():
        Vp=(V(s0+H)-V(s0-H))/(2*H)
        put('cs.rhs.'+nme,dt+[dp[q]+al*(box[q]-Vp*vals[q]) for q in range(2)]+dq[0]+dq[1])
        put('cs.T.'+nme,proj(geo,Tsc([0,1],V(s0)),X))
    m2=mpf(7)/10
    put('rs.f',[vals[0],vals[2]]+vals[4:7]); put('rs.d',ders[0:3]+ders[6:9]+ders[12:21]); put('rs.par',[m2])
    for nme,mm in (('massless',mpf(0)),('mass',m2)):
        put('rs.rhs.'+nme,[dt[0],dp[0]+al*(box[0]-mm**2*vals[0])]+dq[0]); put('rs.T.'+nme,proj(geo,Tsc([0],mm**2*vals[0]**2),X))
    # vector potentials: two real parts
    mu=mpf(8)/10; kap=mpf(13)/10
    AA=[[Quad(r,0,0.5) for _ in range(4)] for _ in range(2)]
    def F(Y,A):
        dA=[[d(A[b],Y,a) for b in range(4)] for a in range(4)]
        return [[dA[a][b]-dA[b][a] for b in range(4)] for a in range(4)]
    def Eup(Y,A):
        f=F(Y,A); nn=geo.nup(Y); g,_=geo.g3i(Y); El=[sum(f[i+1][b]*nn[b] for b in range(4)) for i in range(3)]
        return [sum(g[i,j]*El[j] for j in range(3)) for i in range(3)]
    def curl(Y,A): return [sum(perm(i,j,k)*d(A[k+1],Y,j+1) for j in range(3) for k in range(3)) for i in range(3)]
    def Bup(Y,A): s=geo.g3i(Y)[1]; return [v/s for v in curl(Y,A)]
    def divF(A): # R^a = nabla_b F^{ab}
        def Fu(Y):
            f=F(Y,A); g=geo.gi(Y); t=g*matrix(f)*g.T; return t
        return [sum(d(lambda Y:geo.sq(Y)*Fu(Y)[a,b],X,b) for b in range(4))/geo.sq(X) for a in range(4)]
    def TF(A,w):
        f=F(X,A); f2=sum(f[a][b]*f[c_][e]*gi[a,c_]*gi[b,e] for a in range(4) for b in range(4) for c_ in range(4) for e in range(4))
        return [[w*(sum(f[a][c_]*f[b][e]*gi[c_,e] for c_ in range(4) for e in range(4))-G[a,b]*f2/4) for b in range(4)] for a in range(4)]
    def grads(fn): 
        t=[d(fn,X,k+1) for k in range(3)]
        return [t[k][i] for i in range(len(t[0])) for k in range(3)]
    R=[divF(A) for A in AA]
    E=[Eup(X,A) for A in AA]; dE=[grads(lambda Y,A=A:Eup(Y,A)) for A in AA]; dtE=[d(lambda Y,A=A:Eup(Y,A),X,0) for A in AA]
    A0=AA[0]; B=Bup(X,A0)
    put('mx.f',E[0]+B); put('mx.d',dE[0]+grads(lambda Y:Bup(Y,A0)))
    rE=[dtE[0][i]+al*(R[0][i+1]+be[i]*R[0][0]) for i in range(3)]; rB=d(lambda Y:Bup(Y,A0),X,0)
    put('mx.rhs',rE+rB); put('mx.T',proj(geo,TF(A0,1/(4*pi)),X))
    PS=[Quad(r,0,0.4),Quad(r,0,0.4)]; dPS=[[d(f,X,k+1) for k in range(3)] for f in PS]; dS=[sum(g3[i,j]*q[j] for j in range(3)) for q in dPS for i in range(3)]
    divE=al*R[0][0]; dS=[dS[0:3],dS[3:6]]
    # a B with a divergence, for the cleaning's own terms: B' = B + D, D^i quadratic; the B equation without -beta^i div B
    D=[Quad(r,0,0.3) for _ in range(3)]
    def Dv(Y): return [f(Y) for f in D]
    divD=sum(d(lambda Y:geo.g3i(Y)[1]*D[i](Y),X,i+1) for i in range(3))/sg
    put('mc.f',E[0]+B+[f(X) for f in PS]); put('mc.d',dE[0]+grads(lambda Y:Bup(Y,A0))+dPS[0]+dPS[1]); put('mc.par',[kap])
    put('mc.gradPsi',dS[0]); put('mc.gradphi',dS[1]); put('mc.divE',[divE]); put('mc.bdPsi',[sum(be[k]*dPS[q][k] for k in range(3)) for q in range(2)])
    put('mc.D',Dv(X)); put('mc.dD',grads(Dv)); put('mc.divD',[divD])
    # Proca
    n0=lambda Y,A:-sum(geo.nup(Y)[a]*A[a](Y) for a in range(4))
    ZZ=[Quad(r,0,0.4) for _ in range(2)]
    f=[];dd=[];rh=[]
    Ph=[n0(X,A) for A in AA]
    f+=Ph; dd+=[d(lambda Y,A=A:n0(Y,A),X,k+1) for A in AA for k in range(3)]
    Au=[(lambda Y,A=A:[sum(geo.gi(Y)[a,b]*A[b](Y) for b in range(4)) for a in range(4)]) for A in AA]
    rh+=[d(lambda Y,A=AA[q]:n0(Y,A),X,0)-al*geo.div(Au[q],X)-al*ZZ[q](X) for q in range(2)]
    for A in AA:
        f+=[A[i+1](X) for i in range(3)]; dd+=[d(A[i+1],X,k+1) for i in range(3) for k in range(3)]; rh+=[d(A[i+1],X,0) for i in range(3)]
    for q in range(2):
        gz=[sum(g3[i,j]*d(ZZ[q],X,j+1) for j in range(3)) for i in range(3)]; au=Au[q](X); P=[R[q][a]+mu**2*au[a] for a in range(4)]
        f+=E[q]; dd+=dE[q]; rh+=[dtE[q][i]+al*(P[i+1]+be[i]*P[0])+al*gz[i] for i in range(3)]
    for A in AA:
        f+=curl(X,A); dd+=grads(lambda Y,A=A:curl(Y,A)); rh+=d(lambda Y,A=A:curl(Y,A),X,0)
    for q in range(2):
        f+=[ZZ[q](X)]; dd+=[d(ZZ[q],X,k+1) for k in range(3)]
        rh+=[sum(be[k]*d(ZZ[q],X,k+1) for k in range(3))+al*(al*R[q][0]+mu**2*Ph[q]-kap*ZZ[q](X))]
    put('pr.f',f); put('pr.d',dd); put('pr.rhs',rh); put('pr.par',[mu,kap])
    T=[[mpf(0)]*4 for _ in range(4)]
    for A in AA:
        t=TF(A,1); v=[A[a](X) for a in range(4)]; A2=sum(gi[a,b]*v[a]*v[b] for a in range(4) for b in range(4))
        for a in range(4):
            for b in range(4): T[a][b]+=t[a][b]+mu**2*(v[a]*v[b]-G[a,b]*A2/2)
    put('pr.T',proj(geo,T,X))
out.close(); print('cases',ncase)
