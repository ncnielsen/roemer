# The block's rates (U, A_i, sqrt(g) Phi) against the continuum rates of a smooth state in a smooth curved metric with lapse, shift and K_ij.
import sys, subprocess; sys.path.insert(0,'<SCRATCH>/areas/hydro/py')
import numpy as np
A='<SCRATCH>/areas/eos-mhd'; P=[(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)]
rng=np.random.default_rng(7); kk=rng.uniform(-1.2,1.2,(40,3)); ph=rng.uniform(0,6.28,40)
s=lambda i,x: np.sin(kk[i,0]*x[0]+kk[i,1]*x[1]+kk[i,2]*x[2]+ph[i])
Gam=5/3; xi=0.7
def met(x):
    al=0.8+0.1*s(0,x); be=[0.15*s(1+i,x) for i in range(3)]; g=[(1.3+0.2*s(4,x)),0.1*s(5,x),0.1*s(6,x),(1.2+0.2*s(7,x)),0.1*s(8,x),(1.4+0.2*s(9,x))]; K=[0.2*s(10+i,x) for i in range(6)]
    return al,be,g,K
def det(g): return g[0]*(g[3]*g[5]-g[4]**2)-g[1]*(g[1]*g[5]-g[4]*g[2])+g[2]*(g[1]*g[4]-g[3]*g[2])
def inv(g):
    d=det(g); return [(g[3]*g[5]-g[4]**2)/d,(g[2]*g[4]-g[1]*g[5])/d,(g[1]*g[4]-g[2]*g[3])/d,(g[0]*g[5]-g[2]**2)/d,(g[1]*g[2]-g[0]*g[4])/d,(g[0]*g[3]-g[1]**2)/d]
I=[[0,1,2],[1,3,4],[2,4,5]]
Aamp=[0.9,0.7,0.8]
Af=lambda i,x: Aamp[i]*s(20+i,x)+[0.3*x[1],0.2*x[2],-0.4*x[0]][i]
lin=np.array([[0,.3,0],[0,0,.2],[-.4,0,0]]) # lin[i][j]=d_j A_i
dA=lambda i,j,x: Aamp[i]*kk[20+i,j]*np.cos(sum(kk[20+i,q]*x[q] for q in range(3))+ph[20+i])+lin[i][j]
Bt=lambda x: [dA(2,1,x)-dA(1,2,x),dA(0,2,x)-dA(2,0,x),dA(1,0,x)-dA(0,1,x)]
prim=lambda x: (1+0.2*s(30,x),[0.25*s(31+i,x) for i in range(3)],1+0.2*s(34,x))
Pt=lambda x: 0.3*s(35,x)
def everything(x):
    al,be,g,K=met(x); sg=np.sqrt(det(g)); gi=inv(g); rho,v,p=prim(x); bt=Bt(x); B=[b/sg for b in bt]
    vl=[sum(g[I[i][j]]*v[j] for j in range(3)) for i in range(3)]; Bl=[sum(g[I[i][j]]*B[j] for j in range(3)) for i in range(3)]
    v2=sum(v[i]*vl[i] for i in range(3)); W2=1/(1-v2); B2=sum(B[i]*Bl[i] for i in range(3)); bv=sum(B[i]*vl[i] for i in range(3)); b2=B2/W2+bv**2; ps=p+b2/2; h=1+Gam/(Gam-1)*p/rho; D=rho*np.sqrt(W2); Z=rho*h*W2
    U=[sg*D]+[sg*((Z+B2)*vl[j]-bv*Bl[j]) for j in range(3)]+[sg*(Z+B2-ps-D-0*p)-sg*bv**2*W2*0]
    # E = (rho h + b^2) W^2 - p* - (b^0 alpha)^2, alpha b^0 = W (B.v)
    U[4]=sg*(Z+b2*W2-ps-W2*bv**2-D)
    vt=[al*v[a]-be[a] for a in range(3)]; F=[]
    for a in range(3):
        F.append([U[0]*vt[a]]+[U[1+j]*vt[a]+(al*sg*ps if j==a else 0)-al*sg*(Bl[j]/W2+bv*vl[j])*B[a] for j in range(3)]+[U[4]*vt[a]+al*sg*(ps*v[a]-bv*B[a])])
    bp=[B[i]/np.sqrt(W2)+np.sqrt(W2)*bv*v[i] for i in range(3)]; Sup=[[(Z+b2*W2)*v[i]*v[j]+ps*gi[I[i][j]]-bp[i]*bp[j] for j in range(3)] for i in range(3)]
    return al,be,g,K,sg,gi,bt,U,F,Sup,vt
hs=1e-30
def d(f,x,a): y=[np.asarray(c,dtype=complex)+0 for c in x]; y[a]=y[a]+1j*hs; return f(y)
def exactU(x):
    al,be,g,K,sg,gi,bt,U,F,Sup,vt=everything(x); r=[0*x[0] for _ in range(5)]; S=[0*x[0] for _ in range(5)]
    for a in range(3):
        e=d(everything,x,a); 
        for v in range(5): r[v]=r[v]-np.imag(e[8][a][v]*np.ones_like(x[0]))/hs
        da=np.imag(e[0])/hs; db=[np.imag(q)/hs for q in e[1]]; dg=[np.imag(q)/hs for q in e[2]]
        S[1+a]=S[1+a]-(U[4]+U[0])*da+sum(U[1+k]*db[k] for k in range(3))+0.5*al*sg*sum(Sup[j][k]*dg[I[j][k]] for j in range(3) for k in range(3))
        S[4]=S[4]-sum(gi[I[a][k]]*U[1+k] for k in range(3))*da
    S[4]=S[4]+al*sg*sum(Sup[j][k]*K[I[j][k]] for j in range(3) for k in range(3))
    return [r[v]+S[v] for v in range(5)]
def exactA(x,c):
    a,b=(c+1)%3,(c+2)%3; al,be,g,K,sg,gi,bt,U,F,Sup,vt=everything(x); E=-(vt[a]*bt[b]-vt[b]*bt[a])
    f=lambda y:(lambda m: m[0]*Pt(y)/np.sqrt(det(m[2]))-sum(m[1][j]*Af(j,y) for j in range(3)))(met(y)); return -E-np.imag(d(f,x,c))/hs
def exactP(x):
    r=0
    for j in range(3):
        f=lambda y:(lambda m: m[0]*np.sqrt(det(m[2]))*sum(inv(m[2])[I[j][q]]*Af(q,y) for q in range(3))-m[1][j]*Pt(y))(met(y)); r=r-np.imag(d(f,x,j))/hs
    return r-xi*met(x)[0]*Pt(x)
def run(n,scheme,gh):
    h=1.0/n; D=n+2*gh; i=np.arange(D); X=np.stack(np.meshgrid(i,i,i,indexing='ij')).reshape(3,-1); xc=[(X[a]-gh+0.5)*h for a in range(3)]
    al,be,g,K=met(xc); cols=[*g,*K,al,*be]; dd=[d(met,xc,a) for a in range(3)]
    cols+=[np.imag(dd[a][0])/hs for a in range(3)]+[np.imag(dd[a][1][k])/hs for a in range(3) for k in range(3)]+[np.imag(dd[a][2][k])/hs for a in range(3) for k in range(6)]
    rho,v,p=prim(xc); cols+=[rho,*v,p]; cells=np.stack(cols,1)
    j=np.arange(D+1); V=np.stack(np.meshgrid(j,j,j,indexing='ij')).reshape(3,-1); xv=[(V[a]-gh)*h for a in range(3)]; m=met(xv); verts=np.stack([*m[2],m[0],*m[1]],1)
    ed=lambda c:[xv[a]+(0.5*h if a==c else 0) for a in range(3)]; mag=np.concatenate([Af(c,ed(c)) for c in range(3)]+[Pt(xv)])
    np.concatenate([[Gam,n,h,scheme,xi],cells.ravel(),verts.ravel(),mag]).tofile(A+'/r_in.bin'); subprocess.run([A+'/target/release/probe-eos-mhd','rates',A+'/r_in.bin',A+'/r_out.bin'],check=True)
    o=np.fromfile(A+'/r_out.bin'); assert int(o[0])==gh; nc=D**3; nv=(D+1)**3; ku=o[1:1+5*nc].reshape(nc,5); km=o[1+5*nc:].reshape(4,nv)
    act=np.all((X>=gh)&(X<D-gh),axis=0); ex=exactU(xc); eu=[np.mean(np.abs(ku[act,v]-np.real(ex[v]*np.ones(nc))[act]))/np.mean(np.abs(np.real(ex[v]*np.ones(nc))[act])) for v in range(5)]
    ea=[]
    for c in range(4):
        # interior edges: transverse vertex indices gh+1 .. D-gh-1 (away from the block's edge), along c: active cells
        ok=np.all([(V[a]>=gh)&(V[a]<D-gh) if a==c else (V[a]>gh)&(V[a]<D-gh) for a in range(3)],axis=0); e=np.real(exactA(ed(c),c) if c<3 else exactP(xv)); ea.append(np.mean(np.abs(km[c]-e)[ok])/np.mean(np.abs(e[ok])))
    return np.array(eu+ea)
import os
for name,sc,gh in((('WENO-Z',1,4),) if os.environ.get('MUT') else (('MC',0,2),('WENO-Z',1,4))):
    r=[run(n,sc,gh) for n in((8,16) if os.environ.get('MUT') else (8,16,32))]
    print(name,'relative L1 error of the rates D S1 S2 S3 tau Ax Ay Az Phi'); [print('  n=%2d '%n,' '.join('%.1e'%q for q in e)) for n,e in zip((8,16,32),r)]; print('  order',' '.join('%.2f'%q for q in np.log2(r[-2]/r[-1])))
