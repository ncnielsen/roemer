"""Exact outgoing l-mode of the s=-2 Teukolsky equation on Schwarzschild: f(R)= r psi4^Kin(R)/(r psi4)_inf, time e^{-i w t}, u=t-r*."""
import numpy as np
from scipy.integrate import solve_ivp
def f_out(l,w,M,Rs,rmax=None):
    lam=(l-1)*(l+2)
    # y=r^3 e^{i w r*} f ; Delta^2 d(Delta^-1 y')+V y=0
    def coeffs(r):
        D=r*r-2*M*r;Dp=2*r-2*M;K=r*r*w
        p=3/r+1j*w*r*r/D                       # (ln g)'
        pp=-3/r**2+1j*w*(2*r*D-r*r*Dp)/D**2
        V=(K*K+4j*(r-M)*K)/D-8j*w*r-lam
        # D y'' - D' y' + V y =0 (Delta^2 (Delta^-1 y')' = D y''-D' y')
        return D,2*p*D-Dp, D*(pp+p*p)-Dp*p+V
    rmax=rmax or max(400.,60/abs(w))
    # start: f=1+a1/r+a2/r^2+a3/r^3.. fit by requiring residual zero: solve small lsq
    n=8;rr=np.linspace(rmax,3*rmax,40);A=[];b=[]
    for r in rr:
        D,c1,c0=coeffs(r);A.append([(k*(k+1)*D/r**2-k*c1/r+c0)*(rmax/r)**k for k in range(1,n+1)]);b.append(-c0)
    a=np.linalg.lstsq(np.array(A),np.array(b),rcond=None)[0]
    y0=[1+sum(a),sum(-k*a[k-1]/rmax for k in range(1,n+1))]
    def rhs(r,y): D,c1,c0=coeffs(r);return [y[1],-(c1*y[1]+c0*y[0])/D]
    s=solve_ivp(rhs,(rmax,min(Rs)*.999),np.array(y0,complex),method='DOP853',rtol=1e-11,atol=1e-13,dense_output=True)
    return np.array([s.sol(R)[0] for R in Rs])
if __name__=='__main__':
    # flat check l=2: exact polynomial
    for w in (.1,.2,.4,.55):
        for M in (0.,1.01):
            R=np.array([r*(1+M/2/r)**2 for r in (30.,40.,50.)]);f=f_out(2,w,M,R);x=1/(-1j*w)  # integral
            for l in (2,):
                N=lambda M3,q:(1-(l-1)*(l+2)/2/R*x+(l-1)*(l+2)*(l*l+l-4)/8/R**2*x*x-M3*1.5*M/R**2*x)
                print(w,M,'|f|',np.round(abs(f),5),'N1*f',np.round(abs((1-2/R*x)*f)-1,5),'N2 no M',np.round(abs(N(0,1)*f)-1,5),'N2',np.round(abs(N(1,1)*f)-1,5),'phase',np.round(np.angle(N(1,1)*f),5))
