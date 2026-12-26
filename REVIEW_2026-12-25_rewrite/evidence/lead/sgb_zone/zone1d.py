"""Check 9 (scalar field of a hole without spin at weak coupling): does the zone where the coupling is switched off, inside the horizon but only
one point away from it, change the field ON the horizon?  One dimension, ingoing Kerr-Schild time, mass 1: Box phi = -w(r) G, G = 48/r^6."""
import numpy as np, sys
def switch(r,a,b):
    x=np.clip((r-a)/(b-a),0,1); return x**3*(10-15*x+6*x*x)
def run(h,zone,r0=1.1,outer=230.,t_end=100.,sigma=0.5,every=20.,cfl=0.25,off=0.):
    r=np.arange(r0+off,outer,h); w=np.ones_like(r) if zone is None else switch(r,*zone); two=2/r; src=w*48/r**4
    phi=np.zeros_like(r); pi=np.zeros_like(r)
    def d(u):
        o=np.empty_like(u); o[2:-2]=(-u[4:]+8*u[3:-1]-8*u[1:-3]+u[:-4])/(12*h)
        o[0]=(-25*u[0]+48*u[1]-36*u[2]+16*u[3]-3*u[4])/(12*h); o[1]=(-3*u[0]-10*u[1]+18*u[2]-6*u[3]+u[4])/(12*h)
        o[-1]=(25*u[-1]-48*u[-2]+36*u[-3]-16*u[-4]+3*u[-5])/(12*h); o[-2]=(3*u[-1]+10*u[-2]-18*u[-3]+6*u[-4]-u[-5])/(12*h); return o
    def damp(u):
        o=np.zeros_like(u); o[3:-3]=sigma/(64*h)*(u[6:]-6*u[5:-1]+15*u[4:-2]-20*u[3:-3]+15*u[2:-4]-6*u[1:-5]+u[:-6]); return o
    def rhs(phi,pi):
        s=d(phi); q=(pi/r**2+two*s)/(1+two); return q+damp(phi), d(r**2*(two*q+(1-two)*s))+src+damp(pi)
    dt=cfl*h; out=[]
    n=int(round(t_end/dt)); ev=int(round(every/dt))
    for k in range(1,n+1):
        a=rhs(phi,pi); b=rhs(phi+dt/2*a[0],pi+dt/2*a[1]); c=rhs(phi+dt/2*b[0],pi+dt/2*b[1]); e=rhs(phi+dt*c[0],pi+dt*c[1])
        phi=phi+dt/6*(a[0]+2*b[0]+2*c[0]+e[0]); pi=pi+dt/6*(a[1]+2*b[1]+2*c[1]+e[1])
        if k%ev==0:
            j=np.argsort(abs(r-2))[:6]; j.sort(); H=sum(phi[i]*np.prod([(2-r[m])/(r[i]-r[m]) for m in j if m!=i]) for i in j)
            out.append(100*(H/(11/6)-1))
    return out
if __name__=='__main__':
    print('field on the horizon against 11/6, per cent, at t = 20, 40, 60, 80, 100')
    for h in (0.1,1/15,0.05,0.025):
        for z in (None,(1.5,1.9),(1.2,1.6)):
            print('h = %.4f  zone %-12s'%(h,z),' '.join('%+.4f'%x for x in run(h,z)))
