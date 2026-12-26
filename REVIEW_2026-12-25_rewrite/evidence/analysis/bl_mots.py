# Independent solution: minimal surfaces around BOTH punctures of Brill-Lindquist data (m1=m2=1/2, holes at z=+-d),
# exact conformal factor, shooting from the pole in arc length. H_flat + 4 d_n ln psi = 0.
import sys; sys.path.insert(0, "<SCRATCH>/areas/analysis/py")
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
def lnpsi_grad(rho, z, d):
    r1=np.hypot(rho,z-d); r2=np.hypot(rho,z+d)
    psi=1+0.25/r1+0.25/r2
    return psi, -0.25*(rho/r1**3+rho/r2**3)/psi, -0.25*((z-d)/r1**3+(z+d)/r2**3)/psi
def shoot(z0,d,dense=False):
    def f(s,y):
        rho,z,b,A=y
        psi,gr,gz=lnpsi_grad(rho,z,d)
        dn=np.sin(b)*gr+np.cos(b)*gz
        k2=np.sin(b)/rho if rho>1e-9 else None
        db=-2*dn if k2 is None else -k2-4*dn
        return [np.cos(b),-np.sin(b),db,2*np.pi*psi**4*rho]
    # start a little off the axis with the series
    psi,gr,gz=lnpsi_grad(0.0,z0,d); k=-2*gz; s0=1e-5
    y0=[s0,z0-k*s0**2/2,k*s0,np.pi*psi**4*s0**2]
    ev=lambda s,y:y[1]; ev.terminal=True; ev.direction=-1
    ev2=lambda s,y:y[0]; ev2.terminal=True; ev2.direction=-1
    sol=solve_ivp(f,[s0,12],y0,method="DOP853",rtol=1e-11,atol=1e-13,events=[ev,ev2])
    if len(sol.t_events[0])==0: return np.nan,None
    y=sol.y_events[0][0]
    return y[2]-np.pi/2,(y[0],2*y[3])
for d in [0.25,0.30,0.35,0.37,0.38,0.383,0.384]:
    zs=np.linspace(d+0.01,1.2,600); v=[shoot(z,d)[0] for z in zs]
    out=[]
    for a,b,fa,fb in zip(zs,zs[1:],v,v[1:]):
        if np.isfinite(fa) and np.isfinite(fb) and fa*fb<0 and abs(fa-fb)<1:
            z=brentq(lambda z:shoot(z,d)[0],a,b,xtol=1e-13); g,(re,Ar)=shoot(z,d)
            out.append((z,re,Ar,np.sqrt(Ar/16/np.pi)))
    print("d=%.3f"%d," | ".join("pole %.6f equator %.6f area %.6f Mirr %.6f"%o for o in out))
