"""As zone1d.py for a hole with spin a: the l = 0 part of the scalar field in Kerr-Schild coordinates. pi = (r^2 + a^2/3 + 2r) phi_t - 2r phi_r,
pi_t = d/dr(2r phi_t + Delta phi_r) + w S0, S0 = 1/2 int Sigma G dcos(theta). (The coupling of l = 0 to l = 2 in the terms with d/dt is left out:
it vanishes for the settled field.)  The horizon's average of the settled field is phi_0(r+)."""
import numpy as np
from zone1d import switch
from numpy.polynomial.legendre import leggauss
c,wc=leggauss(64)
def S0(r,a):
    r=np.atleast_1d(r)[:,None]; z=a*c[None,:]; s=r*r+z*z; g=48*(r*r-z*z)*(s**2-16*r*r*z*z)/s**6; return .5*(s*g*wc).sum(1)
def exact(a):
    x,wx=leggauss(400); x,wx=.5*(x+1),.5*wx; rp,rm=1+np.sqrt(1-a*a),1-np.sqrt(1-a*a); t=0.
    for u,w in zip(x,wx):
        r=rp/u; q=rp/(1-(1-u)*x); t+=w*rp/u**2*(S0(q,a)*q**2/rp*(1-u)*wx).sum()/((r-rp)*(r-rm))
    return t
def run(a,h,zone,r0,outer=230.,t_end=100.,sigma=.5,times=(40,60,80,100),cfl=.25,off=0.):
    r=np.arange(r0+off,outer,h); w=np.ones_like(r) if zone is None else switch(r,*zone); src=w*S0(r,a); D=r*r-2*r+a*a; A=r*r+a*a/3+2*r; rp=1+np.sqrt(1-a*a)
    phi=np.zeros_like(r); pi=np.zeros_like(r)
    def d(u):
        o=np.empty_like(u); o[2:-2]=(-u[4:]+8*u[3:-1]-8*u[1:-3]+u[:-4])/(12*h)
        o[0]=(-25*u[0]+48*u[1]-36*u[2]+16*u[3]-3*u[4])/(12*h); o[1]=(-3*u[0]-10*u[1]+18*u[2]-6*u[3]+u[4])/(12*h)
        o[-1]=(25*u[-1]-48*u[-2]+36*u[-3]-16*u[-4]+3*u[-5])/(12*h); o[-2]=(3*u[-1]+10*u[-2]-18*u[-3]+6*u[-4]-u[-5])/(12*h); return o
    def damp(u):
        o=np.zeros_like(u); o[3:-3]=sigma/(64*h)*(u[6:]-6*u[5:-1]+15*u[4:-2]-20*u[3:-3]+15*u[2:-4]-6*u[1:-5]+u[:-6]); return o
    def rhs(phi,pi):
        s=d(phi); q=(pi+2*r*s)/A; return q+damp(phi), d(2*r*q+D*s)+src+damp(pi)
    dt=cfl*h; out=[]; n=int(round(t_end/dt)); ev=[int(round(t/dt)) for t in times]; ex=exact(a)
    for k in range(1,n+1):
        a1=rhs(phi,pi); b=rhs(phi+dt/2*a1[0],pi+dt/2*a1[1]); e=rhs(phi+dt/2*b[0],pi+dt/2*b[1]); f=rhs(phi+dt*e[0],pi+dt*e[1])
        phi=phi+dt/6*(a1[0]+2*b[0]+2*e[0]+f[0]); pi=pi+dt/6*(a1[1]+2*b[1]+2*e[1]+f[1])
        if k in ev:
            j=np.sort(np.argsort(abs(r-rp))[:6]); H=sum(phi[i]*np.prod([(rp-r[m])/(r[i]-r[m]) for m in j if m!=i]) for i in j); out.append(100*(H/ex-1))
    return out
if __name__=='__main__':
    print('exact averages',[round(float(exact(a)),6) for a in (0.,.5,.7)])
    print('field on the horizon against the exact value, per cent, at t = 40, 60, 80, 100')
    for a,h,zone,r0 in ((0.,.1,(1.5,1.9),1.1),(.5,.1,None,1.05),(.5,.1,(1.3,1.7),1.05),(.5,1/15,(1.3,1.7),1.05),(.5,.05,(1.3,1.7),1.05),(.7,.1,None,.9),(.7,.1,(1.2,1.6),.9),(.7,1/15,(1.2,1.6),.9)):
        rows=np.array([run(a,h,zone,r0,off=o*h) for o in (0,.25,.5,.75)])
        print('spin %.1f  h = %.4f  zone %-11s excised below %.2f:'%(a,h,zone,r0),' '.join('%+.3f'%x for x in rows.mean(0)),'   spread over the grid\'s place %.3f'%(rows.max(0)-rows.min(0)).max())
