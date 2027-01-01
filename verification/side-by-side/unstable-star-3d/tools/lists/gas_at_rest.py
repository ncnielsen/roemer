# The static star of both programs on one uniform grid about the centre: the first rates of the gas with each program's formulas.
# An estimate by the reader of both, not the third calculation.
import numpy as np, sys
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
K,G,rc=100.,2.,7.993e-3
def tov():
    def f(r,y):
        rho,m,nu,lr=y; p=K*rho*rho; e=rho+p
        if r<1e-7: return [0,4*np.pi*r*r*e,0,0]
        g=(m+4*np.pi*r**3*p)/(r*(r-2*m))
        return [-(1+2*K*rho)*g/(2*K),4*np.pi*r*r*e,g,(1/np.sqrt(1-2*m/r)-1)/r]
    ev=lambda r,y:y[0]; ev.terminal=True
    s=solve_ivp(f,[1e-8,20],[rc,0,0,0],rtol=1e-10,atol=1e-14,events=ev,max_step=.02)
    r,(p,m,nu,lr)=s.t,s.y; p=K*p*p; R,M=r[-1],m[-1]
    ri=r*np.exp(lr); Rs=.5*(R-M+np.sqrt(R*(R-2*M))); c=Rs/ri[-1]; ri*=c
    al=np.exp(nu-nu[-1])*np.sqrt(1-2*M/R); psi4=(r/ri)**2
    return r,ri,p,al,psi4,M,R,Rs
r,ri,p,al,psi4,M,R,Rs=tov()
x=np.r_[-ri[::-1],ri]; ev=lambda a:CubicSpline(x[::1],np.r_[a[::-1],a])
sp,sa,sg=ev(p),ev(al),ev(psi4)
def metric(X,Y,Z):
    q=np.sqrt(X*X+Y*Y+Z*Z); out=q>=Rs
    qq=np.maximum(q,1e-9)
    a=np.where(out,(1-M/2/qq)/(1+M/2/qq),sa(np.minimum(q,Rs))); g=np.where(out,(1+M/2/qq)**4,sg(np.minimum(q,Rs)))
    return a,g
def gas(X,Y,Z):
    q=np.sqrt(X*X+Y*Y+Z*Z); pr=np.where(q<Rs,np.maximum(sp(np.minimum(q,Rs)),0),0); rho=np.sqrt(pr/K); at=rho<1e-13
    return np.where(at,1e-13,rho),np.where(at,1e-19,pr)
def roll(a,k,ax): return np.roll(a,-k,ax)
def d4(a,ax,h): return (-roll(a,2,ax)+8*roll(a,1,ax)-8*roll(a,-1,ax)+roll(a,-2,ax))/12/h
def d6(a,ax,h): return (45*(roll(a,1,ax)-roll(a,-1,ax))-9*(roll(a,2,ax)-roll(a,-2,ax))+(roll(a,3,ax)-roll(a,-3,ax)))/60/h
def weno(q,ax,b1):
    # left state at the face i+1/2 from cells i-2..i+2
    a,b,c,d,e=[roll(q,k,ax) for k in (-2,-1,0,1,2)]
    def one(a,b,c,d,e):
        s0=b1*(a-2*b+c)**2+.25*(a-4*b+3*c)**2; s1=b1*(b-2*c+d)**2+.25*(b-d)**2; s2=b1*(c-2*d+e)**2+.25*(3*c-4*d+e)**2
        t=abs(s0-s2); w=[g*(1+t/(s+1e-40)) for g,s in((.1,s0),(.6,s1),(.3,s2))]; n=sum(w)
        return (w[0]*(2*a-7*b+11*c)/6+w[1]*(-b+5*c+2*d)/6+w[2]*(2*c+5*d-e)/6)/n
    L=one(a,b,c,d,e)
    a,b,c,d,e=[roll(q,k,ax) for k in (3,2,1,0,-1)]
    return L,one(a,b,c,d,e)
def c8(a):
    for ax in range(3): a=.5*(a+roll(a,1,ax))
    return a   # cell i between points i and i+1
def rates(h,met,face,beta,rs,src):
    n=int(np.ceil(5.6/h)); N=2*n
    c=(np.arange(N)-n+.5)*h; C=np.meshgrid(c,c,c,indexing='ij'); rho,pr=gas(*C); q=np.sqrt(sum(a*a for a in C))
    pt=(np.arange(N)-n)*h; P=np.meshgrid(pt,pt,pt,indexing='ij'); Pa,Pg=metric(*P); Ca,Cg=metric(*C)
    ex=(Ca,Cg)
    if met=='mean': ca,cg=c8(Pa),c8(Pg)
    elif met=='four':
        f=lambda a:a
        def i4(a):
            for ax in range(3): a=(9*(a+roll(a,1,ax))-roll(a,-1,ax)-roll(a,2,ax))/16
            return a
        ca,cg=i4(Pa),i4(Pg)
    else: ca,cg=Ca,Cg
    hh=1+2*pr/rho
    res=[];vis=[];fo=[];dD=0;dT=0
    for ax in range(3):
        if src=='pts4': da,dg=c8(d4(Pa,ax,h)),c8(d4(Pg,ax,h))
        elif src=='pts4i': da,dg=i4(d4(Pa,ax,h)),i4(d4(Pg,ax,h))
        else: da,dg=d6(Ca,ax,h),d6(Cg,ax,h)
        if face=='mean': fa,fg=.5*(ca+roll(ca,1,ax)),.5*(cg+roll(cg,1,ax))
        else:
            g4=lambda a:(9*(a+roll(a,1,ax))-roll(a,-1,ax)-roll(a,2,ax))/16
            fa=g4(ca); fg=g4(1/cg)**-1 if face=='four_chi' else g4(cg)
        rl,rr=weno(rho,ax,beta); pl,pR=weno(pr,ax,beta)
        bad=(rl<=0)|(pl<=0); rl=np.where(bad,rho,rl); pl=np.where(bad,pr,pl)
        bad=(rr<=0)|(pR<=0); rr=np.where(bad,roll(rho,1,ax),rr); pR=np.where(bad,roll(pr,1,ax),pR)
        cs=lambda r,p:np.sqrt(2*p/(r+2*p))
        lam=fa/np.sqrt(fg)*np.maximum(cs(rl,pl),cs(rr,pR)); sq=fg**1.5
        Fp=fa*sq*.5*(pl+pR); FD=-.5*lam*sq*(rr-rl); FT=-.5*lam*sq*(pR-pl)   # v=0: LLF and HLLE are the same formula but for lam
        div=-(Fp-roll(Fp,-1,ax))/h; dD=dD-(FD-roll(FD,-1,ax))/h; dT=dT-(FT-roll(FT,-1,ax))/h
        sqc=cg**1.5; E=rho+pr
        S=sqc*(-E*da+.5*ca*pr*3*dg/cg)
        res.append(div+S); fo.append(Cg**1.5*(rho+2*pr)*abs(da))
    return dict(C=C,q=q,res=res,fo=fo,rho=rho,pr=pr,dD=dD,dT=dT,D=rho*cg**1.5,Dex=rho*Cg**1.5,ca=ca,cg=cg,Ca=Ca,Cg=Cg)
if __name__=='__main__':
    print('TOV M %.6f R %.5f Riso %.5f lapse %.6f'%(M,R,Rs,al[0]))
    conf={'other':('cell','four_chi',1.5,0,'cell6'),'other b13/12':('cell','four_chi',13/12,0,'cell6'),'other+mean faces':('cell','mean',1.5,0,'cell6'),
      'Roemer':('mean','mean',13/12,0,'pts4'),'Roemer b3/2':('mean','mean',1.5,0,'pts4'),'Roemer 4-pt faces':('mean','four',13/12,0,'pts4'),'Roemer fourth_order':('four','four',13/12,0,'pts4i')}
    for h in (.25,.2,.16,.1):
        print('h',h)
        for k,c in conf.items():
            o=rates(h,*c); q=o['q']; v=h**3
            rad=sum(a*b for a,b in zip(o['C'],o['res'])); F=sum(abs(a)*b for a,b in zip(o['C'],o['fo']))
            reg=[(0,1),(1,2),(2,3),(3,3.8),(3.8,5)]
            W=rad.sum()*v; Fs=F.sum()*v
            print('%-20s virial %+.3e | '%(k,W/Fs)+' '.join('%+.1e'%(rad[(q>=a)&(q<b)].sum()/F[(q>=a)&(q<b)].sum()) for a,b in reg)+' | centre cell res/force %+.2e'%(rad[q<h].sum()/F[q<h].sum())+' | mass %+.3e'%(o['D'].sum()/o['Dex'].sum()-1)+' dD_c/D %+.1e'%((o['dD']/o['D'])[q<h].mean())+' dD abs %.1e'%(abs(o['dD']).sum()/o['D'].sum()))
