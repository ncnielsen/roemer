import h5py,numpy as np,os,sys
B=os.path.expanduser('~/scratch/gra_half/')
S=[(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)]; ix={(0,0):0,(0,1):1,(0,2):2,(1,1):3,(1,2):4,(2,2):5}; sy=lambda i,j:ix[min(i,j),max(i,j)]
def load(run,k):
    with h5py.File(B+run+'/star.out4.%05d.athdf'%k) as a, h5py.File(B+run+'/star.out5.%05d.athdf'%k) as b:
        return float(a.attrs['Time']),a['Levels'][()],a['hydro'][()].astype(float),b['hydro'][()].astype(float),a['x1v'][()],a['x2v'][()],a['x3v'][()]
def r(a,k): return np.roll(a,-k,-1)
def weno(a,b1):
    def one(a,b,c,d,e):
        s0=b1*(a-2*b+c)**2+.25*(a-4*b+3*c)**2; s1=b1*(b-2*c+d)**2+.25*(b-d)**2; s2=b1*(c-2*d+e)**2+.25*(3*c-4*d+e)**2
        t=abs(s0-s2); w=[g*(1+t/(s+1e-40)) for g,s in((.1,s0),(.6,s1),(.3,s2))]; n=sum(w)
        return (w[0]*(2*a-7*b+11*c)/6+w[1]*(-b+5*c+2*d)/6+w[2]*(2*c+5*d-e)/6)/n
    return one(*[r(a,k) for k in(-2,-1,0,1,2)]),one(*[r(a,k) for k in(3,2,1,0,-1)])
def inv(g):
    xx,xy,xz,yy,yz,zz=g; d=xx*(yy*zz-yz**2)-xy*(xy*zz-yz*xz)+xz*(xy*yz-yy*xz)
    return [(yy*zz-yz**2)/d,(xz*yz-xy*zz)/d,(xy*yz-xz*yy)/d,(xx*zz-xz**2)/d,(xy*xz-xx*yz)/d,(xx*yy-xy**2)/d],d
i4=lambda a:(9*(a+r(a,1))-r(a,-1)-r(a,2))/16
i2=lambda a:.5*(a+r(a,1))
def m8(a):   # what two linear means (to the corners and back) do along the three axes: cells -> corners by 4 points, corners -> cells by the mean
    for ax in(-1,-2,-3):
        q=(9*(a+np.roll(a,-1,ax))-np.roll(a,1,ax)-np.roll(a,-2,ax))/16; a=.5*(q+np.roll(q,1,ax))
    return a
def rhs(w,z,rec,b1,rs,face,h,cell='cell'):
    chi=z[0]; g=[z[1+k]/chi for k in range(6)]; al=z[18]; be=z[19]
    if cell=='mean': g=[m8(q) for q in g]; al=m8(al); be=m8(be)
    rho,u,p=w[0],w[1:4],w[4]
    W=np.sqrt(1+sum(g[sy(i,j)]*u[i]*u[j] for i in range(3) for j in range(3))); v=[q/W for q in u]
    I=i4 if face=='four' else i2; gf=[I(q) for q in g]; af=I(al); bf=I(be); gi,d=inv(gf); sq=np.sqrt(d) if face!='four' else I(chi)**-1.5
    Q=[rho]+list(u if rec=='Wv' else v)+[p]; LR=[weno(q,b1) for q in Q]; out=[]
    for s in(0,1):
        R,V,P=LR[0][s],[LR[1+k][s] for k in range(3)],LR[4][s]
        fb=lambda a:a if s==0 else r(a,1)
        n=sum(gf[sy(i,j)]*V[i]*V[j] for i in range(3) for j in range(3)); bad=(R<=0)|(P<=0)|((n>=1) if rec=='v' else False)
        R=np.where(bad,fb(rho),R); P=np.where(bad,fb(p),P); V=[np.where(bad,fb(q),a) for a,q in zip(V,(u if rec=='Wv' else v))]
        n=sum(gf[sy(i,j)]*V[i]*V[j] for i in range(3) for j in range(3))
        W=np.sqrt(1+n) if rec=='Wv' else 1/np.sqrt(1-np.minimum(n,1-1e-10)); V=[a/W for a in V] if rec=='Wv' else V
        v2=1-1/W**2; vl=[sum(gf[sy(i,j)]*V[j] for j in range(3)) for i in range(3)]; H=R+2*P; D=R*W*sq; Sx=H*W*W*vl[0]*sq; T=(H*W*W-P)*sq-D
        vt=af*V[0]-bf; U=[D,Sx,T]; F=[D*vt,Sx*vt+af*sq*P,T*vt+af*sq*P*V[0]]
        c2=2*P/H; rt=np.sqrt(np.maximum(c2*(1-v2)*(gi[0]*(1-v2*c2)-V[0]**2*(1-c2)),0)); dn=1-v2*c2
        out.append((U,F,af/dn*(V[0]*(1-c2)-rt)-bf,af/dn*(V[0]*(1-c2)+rt)-bf))
    (UL,FL,lm,lp),(UR,FR,rm,rp)=out
    if rs=='LLF':
        l=np.maximum.reduce([abs(lm),abs(lp),abs(rm),abs(rp)]); f=[.5*(a+b-l*(d-c)) for a,b,c,d in zip(FL,FR,UL,UR)]
    else:
        cp=np.maximum(0,np.maximum(lp,rp)); cm=np.minimum(0,np.minimum(lm,rm)); f=[(cp*a-cm*b+cp*cm*(d-c))/(cp-cm+1e-300) for a,b,c,d in zip(FL,FR,UL,UR)]
    return [-(q-r(q,-1))/h for q in f]
if __name__=='__main__':
  for k in (1,2,3,4):
    t,lev,w,z,x,y,zz=load('o020',k); L=lev==lev.max(); w=w[:,L];z=z[:,L]; X,Y,Z=x[L],y[L],zz[L]
    i=(slice(None),)+(slice(5,33),)*3; q=np.sqrt(X[:,None,None,:]**2+Y[:,None,:,None]**2+Z[:,:,None,None]**2)[i]
    base=('Wv',1.5,'LLF','four','cell'); R0=rhs(w,z,*base[:4],.2,base[4]); d=w[0][i]
    print('t',t,'rho max %.2e'%d.max())
    for name,c in(('v for Wv',('v',1.5,'LLF','four','cell')),('13/12',('Wv',13/12,'LLF','four','cell')),('HLLE',('Wv',1.5,'HLLE','four','cell')),('faces mean of 2',('Wv',1.5,'LLF','two','cell')),('cell metric mean of 8',('Wv',1.5,'LLF','four','mean')),('all five',('v',13/12,'HLLE','two','mean'))):
        R1=rhs(w,z,*c[:4],.2,c[4]); s=[]
        for reg in(q<2.5,(q>=2.5)&(q<5),(q>=5)&(q<11)):
            s.append(' '.join('%.1e'%(abs(a[i]-b[i])[reg].sum()/abs(b[i])[reg].sum()) for a,b in zip(R1[:2],R0[:2])))
        print('  %-24s'%name,' | '.join(s))
