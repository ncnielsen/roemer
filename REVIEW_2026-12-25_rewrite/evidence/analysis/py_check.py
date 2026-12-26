import sys; A="<SCRATCH>/areas/analysis/"; sys.path[:0]=[A+"pypkg",A+"py"]
import numpy as np, numerical_relativity as nr
for tag,mass,order,w0 in [("a",1.0,2,None),("b",0.5,1,0.2)]:
    w=nr.waves(A+"pipe/wave.h5",mass=mass,order=order,omega0=w0); r={}; rows=[]
    for line in open(A+f"pipe/rust_{tag}.txt"):
        f=line.split()
        if len(f)==2: r.setdefault(f[0],[]).append(float(f[1]))
        else: rows.append([float(x) for x in f])
    same=[w.omega0==r["omega0"][0], list(w.e_rad)==r["e_rad"], list(w.j_z)==r["j_z"], list(w.e_rad_formula)==r["e_f"], list(w.j_z_formula)==r["j_f"], w.e_rad_inf==r["e_inf"][0], w.j_z_inf==r["j_inf"][0]]
    csv=np.genfromtxt(A+f"pipe/cli_{tag}.csv",delimiter=",",names=True); bad=0; worst=0.0; n=0; name=csv.dtype.names
    for l,m,i,u,a,b,c,d in rows:
        l,m,i=int(l),int(m),int(i); k=(l,m); n+=1
        bad+= not (w.u[i]==u and w.psi4[k][i]==complex(a,b) and w.strain[k][i]==complex(c,d))
        if i%7==0:
            key=f"l{l}m{m}".replace("-",""); cols=[x for x in name if x.endswith(key+"_re") or x.endswith(key+"_im")]
    print(tag,"module against library, scalars equal to the last bit:",same,"| samples",n,"different",bad)
    head=open(A+f"pipe/cli_{tag}.csv").readline().strip().split(","); dat=np.loadtxt(A+f"pipe/cli_{tag}.csv",delimiter=",",skiprows=1); err=0.0; col={h:i for i,h in enumerate(head)}
    for (l,m) in w.modes:
        for nm,v in (("rpsi4",w.psi4[(l,m)]),("rh",w.strain[(l,m)])):
            c=dat[:,col[f"{nm}_l{l}m{m}_re"]]+1j*dat[:,col[f"{nm}_l{l}m{m}_im"]]; err=max(err,np.max(np.abs(c-v))/np.max(np.abs(w.strain[(2,2)])))
    print(tag,"command line's file against the module: largest difference over the largest strain",err)
w=nr.waves(A+"pipe/wave.h5",mass=1.0,order=3); print("order 3 with three radii: strain is",w.strain,", notes",w.notes)
# exact horizon multipoles of Kerr by quadrature
from numpy.polynomial.legendre import leggauss, Legendre
x,wt=leggauss(200)
for a in (0.6,0.9):
    r=1+np.sqrt(1-a*a); R2=r*r+a*a; R=np.sqrt(R2); curv=2*R2*(r*r-3*a*a*x*x)/(r*r+a*a*x*x)**3
    M=[2*np.pi*R2*np.sum(wt*curv*Legendre.basis(n)(x))*R**n/(8*np.pi) for n in range(5)]
    f=np.array([2*R2*np.sum(wt*(1-X)/2*(3*r*r*a*(y:=X+(1-X)*(x+1)/2)-a**3*y**3)/(r*r+a*a*y*y)**3) for X in x])
    J=[2*np.pi*R2*np.sum(wt*Legendre.basis(n).deriv()(x)*f)*R**(n-1)/(8*np.pi) for n in range(1,5)]
    print("Kerr a",a,"horizon multipoles M_0 %.6f M_2 %.5f M_4 %.5f J_1 %.6f J_3 %.5f; field multipoles M_2 %.5f M_4 %.5f J_3 %.5f"%(M[0],M[2],M[4],J[0],J[2],-a*a,a**4,-a**3))
