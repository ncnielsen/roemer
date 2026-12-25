"""Second solution of the star equations, not using the solver: H21 eqs. (25)-(28) in areal radius for the boson stars, S17 eqs.
(A1)-(A9) in isotropic radius for the Proca stars. Classical Runge-Kutta, bisection on the frequency. Run: python3 independent_stars.py [step factor]"""
import math,sys
from math import exp,sqrt,pi,log
S=float(sys.argv[1]) if len(sys.argv)>1 else 1.0
FIX=True   # 4 pi r^3 p/(r(r-2m)): H21 eq. (25) prints the pressure term without 1/(1-2m/r)
def rk(f,r,y,h):
    k1=f(r,y);k2=f(r+h/2,[a+h/2*b for a,b in zip(y,k1)]);k3=f(r+h/2,[a+h/2*b for a,b in zip(y,k2)]);k4=f(r+h,[a+h*b for a,b in zip(y,k3)])
    return [a+h/6*(b+2*c+2*d+e) for a,b,c,d,e in zip(y,k1,k2,k3,k4)]
def boson(Ac,s0,h,rmax):
    def f(w):
        def g(r,y):
            P,m,A,e=y; a2=A*A
            if s0: q=1-2*a2/s0**2; V=a2*q*q; Vp=q*q-4*a2/s0**2*q
            else: V=a2;Vp=1.
            x=w*w*exp(-2*P); 
            if r==0: return [0,0,e,((Vp-x)*A)/3]
            i=1/sqrt(1-2*m/r); dP=m/(r*(r-2*m))+2*pi*r*(e*e+x*a2-V)*(i*i if FIX else 1)
            return [dP,2*pi*r*r*(e*e+x*a2+V),i*e,-2*e/r-e*dP+i*(Vp-x)*A]
        return g
    def shoot(w,full=False):
        g=f(w);y=[0.,0.,Ac,0.];r=0.;best=None
        while r<rmax:
            y2=rk(g,r,y,h);r+=h
            if y2[2]<0: return (1,r,y)
            if y2[3]>0: return (-1,r,y)
            y=y2
        return (0,r,y)
    lo,hi=.05,1.0      # w with Phi(0)=0; too large -> the field crosses zero
    while shoot(hi)[0]<0: hi*=1.3
    for _ in range(60):
        mid=(lo+hi)/2; s=shoot(mid)
        if s[0]>=0: hi=mid
        else: lo=mid
    # mass and Phi at the point where the tail has died most: just before the last sign change
    s=shoot(lo); r,y=s[1]-h,s[2]
    return y[1],lo*exp(-y[0])*sqrt(1-2*y[1]/r),r,y[2]
def proca(v0,h,rmax):
    c=4*pi
    def f(w):
        def g(r,y):
            F0,F1,p0,p1,V,H,Q=y; a=exp(2*F0); b=exp(2*(F1-F0))
            if r==0: return [0,0,2*c/3*b*V*V,-c/6*b*V*V,0,0,0]
            Vp=-H/(r*w)*(w*w-a); E=Vp+w*H/r
            return [p0,p1,-p0*(2/r+p0+p1)+c*exp(-2*F0)*(E*E+2*exp(2*F1)*V*V), p0*p1-(p1-p0)/r-c*(H*H/r/r+b*V*V), Vp, b*r*w*V-(p0+p1+1/r)*H, 4*pi*exp(F1-F0)*H*(w*H+r*Vp)]
        return g
    def shoot(w):
        g=f(w);y=[0.,0.,0.,0.,v0,0.,0.];r=0.
        while r<rmax:
            y2=rk(g,r,y,h);r+=h
            # the ground state's V has one node; the tail then diverges to one side or the other
            if abs(y2[4])>1.5*v0 or abs(y2[0])>5: return (1 if y2[4]>0 else -1,r,y)
            hist.append((abs(y2[4])+abs(y2[5])/r,r,y2)); y=y2
        return (1 if y[4]>0 else -1,r,y)
    hist=[]
    return shoot,hist
def proca_star(v0,h,rmax):
    shoot,hist=proca(v0,h,rmax)
    a=1; hi=1.+h/10
    while shoot(hi)[0]==a: hi+=.01      # first change of the tail's sign: the fundamental star
    lo=hi-.01
    for _ in range(50):
        mid=(lo+hi)/2
        if shoot(mid)[0]==a: lo=mid
        else: hi=mid
    hist.clear(); shoot(lo); _,r,y=min(hist,key=lambda t:t[0])
    F0,F1,p0,p1=y[:4]; R=exp(F1)*r; d=1+r*p1; m=R/2*(1-d*d)
    return m,lo*exp(-F0)*sqrt(1-2*m/R),y[6]*1.0,r
if __name__=='__main__':
    for n,A,s,h,rm in (('mini',.0124,0,.02*S,150),('S-170',.17,.2,.002*S,40),('S-160',.16,.2,.002*S,40),('S-147',.147,.2,.002*S,40),('S-100',.1,.2,.004*S,50)):
        M,w,r,t=boson(A,s,h,rm); print('%s M = %.6f omega = %.6f (tail %.1e at r = %.1f)'%(n,M,w,t,r),flush=True)
    for n,w0,a,b in (('PS1',.95,.004,.012),('PS2',.90,.015,.03),('PS3',.85,.045,.08)):
        # v0 (field at the centre, lapse 1 there) that gives the frequency w0: secant
        h=.03*S; fa,fb=proca_star(a,h,90)[1]-w0,proca_star(b,h,90)[1]-w0
        for _ in range(7):
            if fa==fb or abs(fb)<1e-10: break
            a,b,fa=b,b-fb*(b-a)/(fb-fa),fb; q=proca_star(b,h,90); fb=q[1]-w0
        print('%s omega = %.7f M = %.6f Q = %.6f (v0 = %.6f, sqrt(4 pi) v0 = %.4f, matched at r = %.1f)'%(n,q[1],q[0],q[2],b,b*sqrt(4*pi),q[3]),flush=True)
