"""How much the greatest mass and the radius at 1.4 solar masses of SLy (a known law) move when each parameter of Read et al. 2009, Table III is moved by half a unit of its last digit.
A small star solver of its own; the four laws of check 2 were not put into it. Crust: their Table II."""
import numpy as np
C=2.99792458e10;G=6.6743e-8;Ms=1.98841e33
def eos(lp,g):
    cr=[(6.80110e-09,1.58425,2.44034e7),(1.06186e-6,1.28733,3.78358e11),(5.32697e1,.62223,2.6278e12),(3.99874e-8,1.35692,None)]
    r1,r2=10**14.7,1e15; k1=10**lp/C**2/r1**g[0]; r0=(cr[3][0]/k1)**(1/(g[0]-cr[3][1]))
    K=[c[0] for c in cr]+[k1,k1*r1**(g[0]-g[1]),k1*r1**(g[0]-g[1])*r2**(g[1]-g[2])]
    Ga=[c[1] for c in cr]+list(g); D=[c[2] for c in cr[:3]]+[r0,r1,r2]
    a=[0]
    for i in range(6):
        r=D[i];p=K[i]*r**Ga[i];p2=K[i+1]*r**Ga[i+1]
        a.append(a[i]+p/((Ga[i]-1)*r)-p2/((Ga[i+1]-1)*r))
    P=[K[i]*D[i]**Ga[i] for i in range(6)]
    def e(p):
        i=int(np.searchsorted(P,p)); r=(p/K[i])**(1/Ga[i]); return r*(1+a[i])+p/(Ga[i]-1)
    def pr(r):
        i=int(np.searchsorted(D,r)); return K[i]*r**Ga[i]
    return e,pr
def star(E,rc,n=1500):
    e,pr=E; U=G*Ms/C**2; # rk4 in ln p : dr/dlnp, dm/dlnp
    pc=pr(rc); s=np.linspace(np.log(pc),np.log(pc*1e-12),n); h=s[1]-s[0]
    def f(s,y):
        r,m=y;p=np.exp(s);ep=e(p); den=(ep+p)*(m+4*np.pi*r**3*p*G/C**2)
        dr=-p*r*(r-2*m)/den*C**2/C**2
        return np.array([dr,4*np.pi*r*r*ep*G/C**2*dr])
    ec=e(pc); r0=1e2; # start small, with central expansion
    y=np.array([r0,4/3*np.pi*r0**3*ec*G/C**2]); pstart=pc-2*np.pi/3*G/C**2*(ec+pc)*(ec+3*pc)*r0**2
    s=np.log(pc)-np.concatenate([[ (pc-pstart)/pc],np.geomspace(1e-7,np.log(1e13),n)])
    for a_,b_ in zip(s[:-1],s[1:]):
        h=b_-a_;k1=f(a_,y);k2=f(a_+h/2,y+h/2*k1);k3=f(a_+h/2,y+h/2*k2);k4=f(b_,y+h*k3);y=y+h/6*(k1+2*k2+2*k3+k4)
    return y[1]/U,y[0]/1e5
def obs(lp,g):
    E=eos(lp,g); a,b=np.log(8e14),np.log(6e15); q=.618034
    for _ in range(26):
        c,d=b-q*(b-a),a+q*(b-a)
        if star(E,np.exp(c))[0]>star(E,np.exp(d))[0]: b=d
        else: a=c
    rm=np.exp((a+b)/2); mm=star(E,rm)[0]; lo,hi=2e14,rm
    for _ in range(26):
        m=(lo*hi)**.5
        if star(E,m)[0]<1.4: lo=m
        else: hi=m
    return np.array([mm,star(E,m)[1]])
b=obs(34.384,(3.005,2.988,2.851)); print("SLy",b,"Read fit",2.049*1.0002,11.736*.9979)
tot=0
for nm,l,g in (("lp",34.3845,(3.005,2.988,2.851)),("g1",34.384,(3.0055,2.988,2.851)),("g2",34.384,(3.005,2.9885,2.851)),("g3",34.384,(3.005,2.988,2.8515))):
    d=100*(obs(l,g)/b-1); tot=tot+abs(d); print(nm,d)
print("sum of |rounding| %",tot)
