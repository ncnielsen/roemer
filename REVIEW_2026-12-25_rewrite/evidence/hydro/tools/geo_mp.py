# the worst cases of geo.py again with 80 digits
import mpmath as mp, numpy as np
mp.mp.dps=80
A='<SCRATCH>/areas/hydro'
X=np.fromfile(A+'/geo_in.bin').reshape(-1,52); R=np.fromfile(A+'/geo_out.bin').reshape(X.shape[0],-1)
P=[(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)]
def full(s):
    m=mp.matrix(3,3)
    for c,(i,j) in enumerate(P): m[i,j]=m[j,i]=mp.mpf(float(s[c]))
    return m
r3=range(3); r4=range(4)
worst={}
def note(k,a,b,sc):
    e=max(abs(mp.mpf(float(x))-y) for x,y in zip(a,b))/sc; worst[k]=max(worst.get(k,0),float(e))
cases=[1442,1005,1000,168,152,849,1782,776,4326//3,3248//3]+list(range(0,2000,40))
for n in cases:
    c=X[n]; r=R[n]; Gam=mp.mpf(float(c[0])); g=full(c[1:7]); K=full(c[7:13]); al=mp.mpf(float(c[13])); be=[mp.mpf(float(x)) for x in c[14:17]]
    da=[mp.mpf(float(x)) for x in c[17:20]]; db=[[mp.mpf(float(c[20+3*i+k])) for k in r3] for i in r3]; dg=[full(c[29+6*i:35+6*i]) for i in r3]
    w=[mp.mpf(float(x)) for x in c[47:52]]
    bl=[sum(g[i,j]*be[j] for j in r3) for i in r3]; G=mp.matrix(4,4); G[0,0]=-al**2+sum(be[i]*bl[i] for i in r3)
    for i in r3:
        G[0,1+i]=G[1+i,0]=bl[i]
        for j in r3: G[1+i,1+j]=g[i,j]
    GI=G**-1; sg=mp.sqrt(mp.det(g)); sq=al*sg
    def state(w):
        rho,v,p=w[0],w[1:4],w[4]; W=1/mp.sqrt(1-sum(v[i]*g[i,j]*v[j] for i in r3 for j in r3)); u=[W/al]+[W*(v[i]-be[i]/al) for i in r3]
        h=1+Gam/(Gam-1)*p/rho; T=mp.matrix(4,4)
        for a in r4:
            for b in r4: T[a,b]=rho*h*u[a]*u[b]+p*GI[a,b]
        J=[al*T[a,0] for a in r4]; Tm=T*G
        U=[sq*rho*u[0]]+[sq*Tm[0,1+j] for j in r3]+[sq*J[0]-sq*rho*u[0]]
        F=[[sq*rho*u[1+a]]+[sq*Tm[1+a,1+j] for j in r3]+[sq*J[1+a]-sq*rho*u[1+a]] for a in r3]
        return U,F,T
    U,F,T=state(w)
    gm=max(mp.sqrt(g[i,i]) for i in r3)
    note('D',r[:1],U[:1],U[0]); note('S (rel. to E)',r[1:4],U[1:4],(U[4]+U[0])*gm); note('tau (own size)',r[4:5],U[4:5],U[4]); note('tau (rel. to E)',r[4:5],U[4:5],U[4]+U[0])
    dG=[mp.matrix(4,4) for _ in r4]
    def fill(M,dgk,dbk,dak):
        b=[sum(dgk[i,j]*be[j]+g[i,j]*dbk[j] for j in r3) for i in r3]
        for i in r3:
            M[0,1+i]=M[1+i,0]=b[i]
            for j in r3: M[1+i,1+j]=dgk[i,j]
        M[0,0]=-2*al*dak+sum(be[i]*dgk[i,j]*be[j] for i in r3 for j in r3)+2*sum(be[i]*g[i,j]*dbk[j] for i in r3 for j in r3)
    for k in r3: fill(dG[1+k],dg[k],db[k],da[k])
    gt=mp.matrix(3,3)
    for i in r3:
        for j in r3: gt[i,j]=-2*al*K[i,j]+sum(be[k]*dg[k][i,j]+g[k,j]*db[i][k]+g[i,k]*db[j][k] for k in r3)
    fill(dG[0],gt,[mp.mpf('0.3'),mp.mpf('-0.7'),mp.mpf('0.2')],mp.mpf('0.9'))
    mom=[sq/2*sum(T[a,b]*dG[1+j][a,b] for a in r4 for b in r4) for j in r3]
    # grad n: d_mu n_nu - Gamma^s_{mu nu} n_s, n_nu=(-al,0,0,0)
    dal=[mp.mpf('0.9')]+da; en=mp.mpf(0)
    for m in r4:
        for k in r4:
            Gs=sum(GI[0,l]*(dG[m][l,k]+dG[k][m,l]-dG[l][m,k])/2 for l in r4)
            gn=(-dal[m] if k==0 else 0)+Gs*al; en-=sq*T[m,k]*gn
    s0=26; note('src mom (own size)',r[s0+1:s0+4],mom,max(abs(x) for x in mom)); 
    big=sq*max(abs(T[a,b]*al*al) for a in r4 for b in r4)
    note('src energy (own size)',r[s0+4:s0+5],[en],abs(en))
    for a in r3: note('flux (largest comp.)',r[5+7*a:10+7*a],F[a],max(abs(x) for x in F[a]))
    # speeds: 80-digit central differences and the pencil's eigenvalues
    h=mp.mpf(10)**-30; JU=mp.matrix(5,5); JF=[mp.matrix(5,5) for _ in r3]
    for j in range(5):
        sc=w[j] if j in(0,4) else mp.mpf(1); wp=list(w); wm=list(w); wp[j]+=h*sc; wm[j]-=h*sc
        Up,Fp,_=state(wp); Um,Fm,_=state(wm)
        for i in range(5):
            JU[i,j]=(Up[i]-Um[i])/(2*h)
            for a in r3: JF[a][i,j]=(Fp[a][i]-Fm[a][i])/(2*h)
    gi=g**-1
    for a in r3:
        ev=sorted([mp.re(x) for x in mp.eig(JU**-1*JF[a],left=False,right=False)]); note('speeds (rel. to light)',r[5+7*a+5:5+7*a+7],[ev[0],ev[-1]],al*mp.sqrt(gi[a,a]))
        note('middle speed alpha v-beta',[float(ev[2])],[al*w[1+a]-be[a]],al*mp.sqrt(gi[a,a]))
    # projections
    E=al**2*T[0,0]; vl=[-sum(al*T[0,m]*G[m,1+i] for m in r4) for i in r3]
    # S_i = -gamma_i^nu n^mu T_{mu nu}: with T_{mu nu}
    Tl=G*T*G; nu=[1/al]+[-b/al for b in be]
    Si=[-sum(nu[m]*Tl[m,1+i] for m in r4) for i in r3]; Sij=[Tl[1+i,1+j] for i,j in P]; Sm=mp.matrix(3,3)
    for cc,(i,j) in enumerate(P): Sm[i,j]=Sm[j,i]=Sij[cc]
    tr=sum(gi[i,j]*Sm[i,j] for i in r3 for j in r3)
    for name,off in (('points',31),('cells',42)):
        s=r[off:off+11]; note('E '+name,s[:1],[E],E); note('S_i '+name,s[1:4],Si,E*gm); note('S_ij '+name,s[4:10],Sij,max(abs(x) for x in Sij)); note('S '+name,s[10:],[tr],tr)
for k,v in worst.items(): print(f'{k:28s} largest {v:.1e}')
print(len(cases),'cases')
