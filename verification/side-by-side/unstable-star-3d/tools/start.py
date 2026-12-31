"""The star of ../PLAN.md at t = 0 from its equation: mass, rest mass, the density at the cells that are read, and how much the rest mass changes when the metric\nin a cell is the mean of its eight corners (section 12; Roemer averages the first of the three, the components of the metric)."""
import numpy as np
K,rc=100.,7.993e-3
def f(r,y):
    P,m,mb,lR=y; P=max(P,0); rho=(P/K)**.5; e=rho+P
    g=1/(1-2*m/r) if r>0 else 1
    return np.array([-(e+P)*(m+4*np.pi*r**3*P)/(r*r)*g if r>0 else 0,4*np.pi*r*r*e,4*np.pi*r*r*rho*g**.5,(g**.5-1)/r if r>0 else 0])
r,h=1e-6,1e-3; y=np.array([K*rc**2,0,0,0.]); T=[]
while y[0]>1e-14 and r<20:
    k1=f(r,y);k2=f(r+h/2,y+h/2*k1);k3=f(r+h/2,y+h/2*k2);k4=f(r+h,y+h*k3); n=y+h/6*(k1+2*k2+2*k3+k4)
    if n[0]<=0: break
    y=n;r+=h;T.append((r,(y[0]/K)**.5/rc,y[1],y[2],y[3]))
T=np.array(T); R,M=T[-1,0],T[-1,2]
Rb=(R-M+(R*R-2*M*R)**.5)/2; C=Rb/(R*np.exp(T[-1,4])); iso=C*T[:,0]*np.exp(T[:,4])
print('M',M,'Mb',T[-1,3])
for x in (.125,.375,.625,.875,1.125,1.375,1.625): 
    q=(x*x+2*.125**2)**.5; print(x,round(q,4),np.interp(q,iso,T[:,1]))
# D = rho*sqrt(gamma) with the metric at a cell's centre as the mean of its eight corners: error h^2/8 * Laplacian
r=iso[5:]; psi=(T[:,0]/iso)[5:]**.5; rho=T[5:,1]*rc
def lap(f): d=np.gradient(f,r); return np.gradient(r*r*d,r)/r**2
I=lambda g: np.trapezoid(g*4*np.pi*r*r,r)
print("exact rest mass again",I(rho*psi**6))
for name,fac in (('gamma_ij',lap(psi**4)*1.5*psi**2),('chi=psi^-4',lap(psi**-4)*(-1.5)*psi**10),('chi=psi^-2',lap(psi**-2)*(-3)*psi**8)):
    for h in (.25,.2): print(name,h,I((rho*fac*h*h/8)[20:]) / I(rho*psi**6) if 0 else np.trapezoid((rho*fac*h*h/8*4*np.pi*r*r)[20:-20],r[20:-20])/I(rho*psi**6))
