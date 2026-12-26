"""Independent check of HYD-1: the force left over in a star at rest when only the metric is averaged as the code does it
(pressure and density exact everywhere).  TOV star in isotropic coordinates, K = 100, Gamma = 2, rho_c = 1.28e-3."""
import sys; sys.path.insert(0,'<SCRATCH>/areas/analysis/py')
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
K,G,rc=100.,2.,1.28e-3
rho=lambda p:(np.maximum(p,0)/K)**(1/G)
eps=lambda p:rho(p)+p/(G-1)                      # total energy density
pc=K*rc**G
# in isotropic radius r: psi^4 = (R/r)^2, unknowns R(r), m, p, ln alpha; dR/dr = R/r sqrt(1-2m/R)
def f(r,y):
    R,m,p,la=y; q=np.sqrt(max(1-2*m/R,1e-12)); dR=R/r*q
    dp=-(eps(p)+p)*(m+4*np.pi*R**3*p)/(R*(R-2*m)); return [dR,4*np.pi*R*R*eps(p)*dR,dp*dR,(m+4*np.pi*R**3*p)/(R*(R-2*m))*dR]
r0=1e-4; surf=lambda r,y:y[2]-1e-14; surf.terminal=True
s=solve_ivp(f,(r0,30),[r0,4/3*np.pi*r0**3*eps(pc),pc,0.],rtol=1e-12,atol=1e-18,events=surf,dense_output=True,max_step=0.02)
rs,(R,M,_,la)=s.t[-1],s.y[:,-1]
rho_iso=0.5*(np.sqrt(R*R-2*M*R)+R-M); lam=rho_iso/rs                 # scale so that the outside is Schwarzschild in isotropic coordinates
shift=np.log((1-M/(2*rho_iso))/(1+M/(2*rho_iso)))-la
print('M = %.5f, R = %.4f (areal), isotropic radius %.4f'%(M,R,rho_iso))
t=np.linspace(r0,rs,6000); Y=s.sol(t); x=t*lam
psi=CubicSpline(np.r_[-x[::-1],x],np.r_[np.sqrt(Y[0]/x)[::-1],np.sqrt(Y[0]/x)]); al=CubicSpline(np.r_[-x[::-1],x],np.r_[np.exp(Y[3]+shift)[::-1],np.exp(Y[3]+shift)])
pr=CubicSpline(np.r_[-x[::-1],x],np.r_[Y[2][::-1],Y[2]])
def fields(X):
    r=np.sqrt((X**2).sum(-1)); return np.where(r<rho_iso,al(r),(1-M/2/r)/(1+M/2/r)), np.where(r<rho_iso,psi(r),1+M/2/r)**4, np.where(r<rho_iso,np.maximum(pr(r),0),0)
def d4(F,X,a,h):
    e=np.zeros(3); e[a]=h; return (8*(F(X+e)-F(X-e))-(F(X+2*e)-F(X-2*e)))/(12*h)
A=lambda X:fields(X)[0]; P4=lambda X:fields(X)[1]
corners=np.array([[i,j,k] for i in(-.5,.5) for j in(-.5,.5) for k in(-.5,.5)])
def cell(X,h,how):
    """alpha, psi^4 and their x-derivatives at the cell centre X"""
    if how=='exact':
        e=1e-3; return A(X),P4(X),d4(A,X,0,e),d4(P4,X,0,e)
    C=X+corners*h; return A(C).mean(),P4(C).mean(),d4(A,C,0,h).mean(),d4(P4,C,0,h).mean()
def left_over(r,h,cells,faces,dirn):
    X=r*np.array(dirn)/np.linalg.norm(dirn); e=np.array([h,0,0])
    # flux of S_x at rest: sqrt(gamma) alpha p, exact p at the faces
    def flux(Xf):
        if faces=='exact': a,g=A(Xf),P4(Xf)
        else:
            u,v=cell(Xf-e/2,h,'mean'),cell(Xf+e/2,h,'mean'); a,g=(u[0]+v[0])/2,(u[1]+v[1])/2
        return a*g**1.5*fields(Xf)[2]
    a,g,da,dg=cell(X,h,cells); p=fields(X)[2]; E=eps(p)
    src=a*g**1.5*1.5*p*dg/g-g**1.5*E*da
    return (-(flux(X+e/2)-flux(X-e/2))/h+src)/(g**1.5*(E+p)*abs(da))
print('force left over / weight along x, pressure exact; columns: metric at cells / at faces')
for r in (1.,4.,6.):
    for h in (1.,.5,.25,.125):
        print('r %.0f h %.3f  mean/mean %+.2e  exact/mean %+.2e  mean/exact %+.2e  exact/exact %+.2e'%(r,h,*[left_over(r,h,c,f,(1,0,0)) for c,f in (('mean','mean'),('exact','mean'),('mean','exact'),('exact','exact'))]))
