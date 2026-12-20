"""The exact radial modes of the test star (K = 100, Gamma = 2, rho_c = 1.28e-3) with the spacetime fixed (Cowling), and what the
two-period fit of solver/tests/convergence_tov_fmode.rs makes of them. No simulation: plain Python, about 30 s.

Linear isentropic radial flow on ds2 = -al^2 dt^2 + a^2 dr^2 + r^2 dO, from the conservation of baryons and the irrotational momentum
equation d_t(h u_r) = d_r(h u_t):
  d_t(a r^2 dn) = -d_r y with y = al r^2 n v, and d_t(h a v) = -d_r(al dh), dh = h cs^2 dn/n.
With y = n q and frequency w: q' = z a r^2/(al h cs^2) - q h'/(h cs^2), z' = -w^2 h a q/(al r^2); regular at the centre, and at the surface
z a r^2/al = q h' (the Lagrangian enthalpy perturbation vanishes).

Result: F 2.6861, H1 4.5494, H2 6.3411 kHz. A signal made of these modes, with the amplitudes the test's velocity v ~ r/R excites, fitted over two
F periods with one drifting sinusoid gives 2.671 kHz: the overtones pull the fit 0.55 % low.
"""
import math
K,G=100.,2.; MS=4.925490947e-6
def star(rc,w2,N):
    # independent variable: r; unknowns m, lnal, H=ln h, q, z ; n = (e^H-1)/(2K)
    def f(r,s):
        m,la,H,q,z=s; h=math.exp(H); n=max((h-1)/(2*K),0.); p=K*n*n; e=n+p
        a2=1/(1-2*m/r) if m>0 else 1.; a=math.sqrt(a2); al=math.exp(la)
        dla=a2*(m/r**2+4*math.pi*r*p); dH=-dla; hcs2=2*K*n
        dq=z*a*r*r/(al*hcs2)-q*(h*dH)/hcs2
        dz=-w2*h*a*q/(al*r*r)
        return (4*math.pi*r*r*e,dla,dH,dq,dz)
    H0=math.log(1+2*K*rc); n=rc; h=math.exp(H0); al=1.
    r=1e-4; q0=r**3  # y~r^3: q=r^3, z from y'=3r^2 n
    s=[4*math.pi/3*r**3*(rc+K*rc*rc),0.,H0,q0,3*al*h*(2*K*n/h)]
    return f,r,s,H0
def shoot(rc,w2,N,R=None):
    f,r,s,H0=star(rc,w2,N)
    # step so that H falls to eps: steps limited to a fraction of the distance to the surface
    while True:
        k1=f(r,s); d=s[2]/-k1[2]           # distance to the surface (estimate)
        if d<1e-7: break
        dr=min(9.6/N,0.02*d*2000/N) if r>0.05 else r*0.05
        k2=f(r+dr/2,[x+dr/2*k for x,k in zip(s,k1)]); k3=f(r+dr/2,[x+dr/2*k for x,k in zip(s,k2)]); k4=f(r+dr,[x+dr*k for x,k in zip(s,k3)])
        s=[x+dr/6*(a+2*b+2*c+e) for x,a,b,c,e in zip(s,k1,k2,k3,k4)]; r+=dr
    m,la,H,q,z=s; a=1/math.sqrt(1-2*m/r); hp=math.exp(H)*f(r,s)[2]
    # normalise the lapse: alpha(R)=sqrt(1-2M/R); w scales with it
    c=math.sqrt(1-2*m/r)/math.exp(la)
    return z*a*r*r/math.exp(la)-q*hp,m,r+s[2]/-f(r,s)[2],c
def modes(rc,N,nm=3):
    out=[]; w=0.005; F0=shoot(rc,w*w,N)[0]
    while len(out)<nm:
        w1=w*1.04; F1,m,R,c=shoot(rc,w1*w1,N)
        if F0*F1<0:
            a,b,fa=w,w1,F0
            for _ in range(40):
                q=(a+b)/2; fq=shoot(rc,q*q,N)[0]
                if fa*fq<=0: b=q
                else: a,fa=q,fq
            out.append((a+b)/2)
        w,F0=w1,F1
    return [x*c/(2*math.pi)/MS/1e3 for x in out],m,R

rc=1.28e-3; N=1000
fs,m,R=modes(rc,N,5)
print("M = %.5f, R = %.4f"%(m,R))
def prof(w2):
    f,r,s,H0=star(rc,w2,N); out=[]
    while True:
        k1=f(r,s); d=s[2]/-k1[2]
        if d<1e-6: break
        h=math.exp(s[2]); out.append((r,s[3],(h-1)/(2*K),h,math.exp(s[1]),1/math.sqrt(1-2*s[0]/r)))
        dr=min(9.6/N,0.02*d*2000/N) if r>0.05 else r*0.05
        k2=f(r+dr/2,[x+dr/2*k for x,k in zip(s,k1)]); k3=f(r+dr/2,[x+dr/2*k for x,k in zip(s,k2)]); k4=f(r+dr,[x+dr*k for x,k in zip(s,k3)])
        s=[x+dr/6*(a+2*b+2*c+e) for x,a,b,c,e in zip(s,k1,k2,k3,k4)]; r+=dr
    return out
c=shoot(rc,1e-4,N)[3]
P=[prof((2*math.pi*f*1e3*MS/c)**2) for f in fs]
def ip(u,v): # int h a n/(al r^2) q1 q2 dr
    g=[p[3]*p[5]*p[2]/(p[4]*p[0]**2)*a*b for p,a,b in zip(P[0],u,v)]; r=[p[0] for p in P[0]]
    return sum((g[i]+g[i+1])/2*(r[i+1]-r[i]) for i in range(len(g)-1))
Q=[[p[1] for p in X] for X in P]; q0=[p[4]*p[0]**2*p[0]/R for p in P[0]]  # v ~ r/R; the test sets the contravariant velocity, a factor a that is neglected here
C=[ip(q0,q)/ip(q,q) for q in Q]; print("orthogonality F-H1:",ip(Q[0],Q[1])/math.sqrt(ip(Q[0],Q[0])*ip(Q[1],Q[1])))
w=[2*math.pi*f*1e3*MS for f in fs]; A=[a/x for a,x in zip(C,w)]; print("modes kHz",["%.4f"%f for f in fs],"density amplitudes rel. to F",["%.3f"%(a/A[0]) for a in A])
def fit(t,y):
    def res(om):
        B=[[1,x,math.cos(om*x),math.sin(om*x)] for x in t]; M=[[sum(b[i]*b[j] for b in B) for j in range(4)]+[sum(b[i]*v for b,v in zip(B,y))] for i in range(4)]
        for i in range(4):
            k=max(range(i,4),key=lambda k:abs(M[k][i])); M[i],M[k]=M[k],M[i]
            for j in range(4):
                if j!=i: g=M[j][i]/M[i][i]; M[j]=[p-g*q for p,q in zip(M[j],M[i])]
        X=[M[i][4]/M[i][i] for i in range(4)]; return sum((v-sum(p*q for p,q in zip(X,b)))**2 for b,v in zip(B,y))
    s=t[-1]; lo,hi=math.pi/s,12*math.pi/s; om=min((lo+(hi-lo)*i/400 for i in range(401)),key=res); d=(hi-lo)/400; a,b=om-d,om+d
    for _ in range(40):
        p,q=b-.618034*(b-a),a+.618034*(b-a)
        if res(p)<res(q): b=q
        else: a=p
    return (a+b)/4/math.pi/MS/1e3
for per in (2,3,4,5):
    T=per/(2.701e3*MS); dt=0.125; n=math.ceil(T/dt); t=[k*dt for k in range(n+1)]
    for name,tau in (("no damping",1e99),("overtones damped within 1 period",1/(2.701e3*MS))):
        y=[sum(a*math.sin(x*u)*(math.exp(-u/tau) if i else 1) for i,(a,x) in enumerate(zip(A,w))) for u in t]
        f=fit(t,y); print(f"{per} periods, {name}: fit {f:.4f} kHz ({100*(f/fs[0]-1):+.2f} % from F)")
