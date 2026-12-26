"""The path of one moving boson star in the solver's own coordinates, from linear theory, without a free parameter.

The data are the boosted star with its own lapse and shift. The gauge conditions then move the coordinates:
  d_t beta = 3/4 Gamma - eta beta,  d_t alpha = -2 K  (1+log),
  d_t Gamma = lap beta + 1/3 grad div beta - 4/3 grad K - 16 pi j,  d_t K = -lap alpha + 4 pi rho   (linear Einstein equations).
The data's own gauge is the boosted static one, h_0i = 4 phi v_i, K_0 = v.grad phi, alpha_0 = 1 + phi, lap phi = 4 pi rho.
The difference of the two is a change of coordinates zeta: beta - beta_0 = d_t zeta + grad zeta_0, K - K_0 = lap zeta_0, and
the star, which moves with v in the data's coordinates, stands at v t - zeta(t, star) in the run's.
Every Fourier mode is a linear system with constant coefficients in the frame that moves with the star; it is stepped by its matrix exponential.
"""
import numpy as np, sys
from scipy.linalg import expm
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq

def star(A0=0.05):
    """Mini boson star: V = A^2; polar-areal shooting; returns M, isotropic radius R, and the source rho sqrt(gamma) as a function of R"""
    def rhs(r,y,w):
        Phi,m,A,eta=y; X2=1/(1-2*m/r); X=np.sqrt(X2); e=np.exp(-2*Phi); V=A*A
        dP=m/(r*(r-2*m))+2*np.pi*r*X2*(eta**2+w*w*e*A*A-V)
        return [dP,2*np.pi*r*r*(eta**2+w*w*e*A*A+V),X*eta,-2*eta/r-eta*dP+X*(1-w*w*e)*A]
    def shoot(w,rend=60,dense=False):
        ev=lambda r,y,w:abs(y[2])-1.2*A0; ev.terminal=True
        z=lambda r,y,w:y[2]; z.terminal=True
        return solve_ivp(rhs,(1e-6,rend),[0,0,A0,0],args=(w,),rtol=1e-11,atol=1e-14,events=(ev,z),dense_output=dense)
    lo,hi=1.0,1.5   # (with Phi(0) = 0) below the ground state's frequency the field grows, above it crosses zero
    for _ in range(60):
        w=0.5*(lo+hi); s=shoot(w)
        if len(s.t_events[1]): hi=w
        else: lo=w
    s=shoot(lo,dense=True); r=np.linspace(1e-3,s.t[-1],6000); Phi,m,A,eta=s.sol(r)
    k=np.argmin(np.abs(A)+ (r<5)*1); r,Phi,m,A,eta=[q[:k] for q in (r,Phi,m,A,eta)]
    # continue the field by its decay
    M=m[-1]; X=1/np.sqrt(1-2*m/r)
    shift=0.5*np.log(1-2*M/r[-1])-Phi[-1]; w=lo*np.exp(shift); Phi=Phi+shift
    # isotropic radius: f' = f (X-1)/r
    g=(X-1)/r; lnf=np.concatenate([[0],np.cumsum(0.5*(g[1:]+g[:-1])*np.diff(r))]); R=np.exp(lnf)*r
    Rout=r[-1]*0.25*(1+np.sqrt(1-2*M/r[-1]))**2; R*=Rout/R[-1]
    N=4*np.pi*np.trapezoid(X*r*r*w*A*A*np.exp(-Phi),r)
    return dict(M=M,w=w,N=N,r=r,R=R,m=m,Phi=Phi,X=X,A=A,eta=eta)

def path(M,F,W,v=0.1,eta=0.7,t=None,start='own',lapse='1+log',shift='gamma',nk=220,nmu=24,kmax=6.0,dt=0.4,phi_c=None):
    """How far the star lags at the times 0, dt, 2 dt, ... F(k): the form factor of the mass, F(0) = 1.  W(k): (w, k dw/dk) of the density w = |phi|^2
    whose centroid the solver calls the star's place.  With x' = x - zeta the centroid moves by - int [zeta_i w + k_i k_j/k zeta_j w'] over the modes."""
    t=np.arange(0,400+dt,dt); mu,wm=np.polynomial.legendre.leggauss(nmu); mu=0.5*(mu+1); wm=0.5*wm     # even in mu together with the conjugate
    # k grid: logarithmic from 1e-4 to kmax
    x,wx=np.polynomial.legendre.leggauss(nk); a,b=np.log(2e-4),np.log(kmax); k=np.exp(0.5*(b-a)*x+0.5*(a+b)); wk=0.5*(b-a)*wx*k
    Z=np.zeros(len(t))
    for q,wq in zip(k,wk):
        rho=M*F(q); ph=-4*np.pi*rho/q**2; w0,w1=W(q)
        for m,w in zip(mu,wm):
            # state in the star's frame: a, K, bL, bT, GL, GT, z0, zL, zT, 1 ; vector parts along k and across it; v_L = v m, v_T = v sqrt(1-m^2)
            vL,vT=v*m,v*np.sqrt(1-m*m); s=1j*q*vL; n=10; L=np.zeros((n,n),complex)
            for i in range(9): L[i,i]+=s
            a_,K_,bL,bT,GL,GT,z0,zL,zT,one=range(10)
            if lapse=='1+log': L[a_,K_]=-2
            else: L[a_,K_]=-1
            L[K_,a_]=q*q; L[K_,one]=4*np.pi*rho
            if shift=='gamma':
                L[bL,GL]=.75; L[bL,bL]+=-eta; L[bT,GT]=.75; L[bT,bT]+=-eta
            else:   # harmonic coordinates: d_t beta_i = Gamma_i - d_i alpha + (1/2) d_i ln det ... = conformal Gamma - grad alpha - 2 grad(phi_conf); see harmonic()
                raise ValueError
            L[GL,bL]=-q*q*4/3; L[GL,K_]=-4/3*1j*q; L[GL,one]=-16*np.pi*rho*vL
            L[GT,bT]=-q*q; L[GT,one]=-16*np.pi*rho*vT
            K0=1j*q*vL*ph; b0L,b0T=4*ph*vL,4*ph*vT
            # z0 is algebraic: K - K0 = -q^2 z0
            for zz,bb,b0,c in ((zL,bL,b0L,1j*q),(zT,bT,b0T,0)):
                L[zz,bb]+=1; L[zz,one]+=-b0
                if c: L[zz,K_]+=c/q**2; L[zz,one]+=-c*K0/q**2     # - i q z0 = + i q (K-K0)/q^2
            y=np.zeros(n,complex); y[one]=1; y[a_]=ph; y[K_]=K0
            if start=='own': y[bL],y[bT]=b0L,b0T
            keep=[a_,K_,bL,bT,GL,GT,zL,zT,one]; L=L[np.ix_(keep,keep)]; y=y[keep]; P=expm(L*dt)
            out=np.empty(len(t)); 
            for i in range(len(t)):
                out[i]=(y[6]*m*(w0+w1)+y[7]*np.sqrt(1-m*m)*w0).real; y=P@y
            Z+=out*w*wq*4*np.pi*q*q/(2*np.pi)**3
    return t,Z

if __name__=='__main__':
    st=star(); print('star: M = %.6f (project 0.610319), N = %.6f (0.627267), omega = %.6f (0.895235)'%(st['M'],st['N'],st['w']))
    R,r=st['R'],st['r']; dm=np.gradient(st['m'],R); dm/=np.trapezoid(dm,R)         # mass per isotropic radius
    F=lambda q: np.trapezoid(dm*np.sinc(q*R/np.pi),R)
    a2=st['A']**2; n2=np.trapezoid(a2*R*R,R)
    def W(q):
        x=q*R; j=np.sinc(x/np.pi); return np.trapezoid(a2*R*R*j,R)/n2, np.trapezoid(a2*R*R*(np.cos(x)-j),R)/n2
    print('centre: 1 - alpha^2/psi^4 = %.4f in the star\'s own metric, 4 |phi| = %.4f in the linear theory; alpha = %.4f, psi^4 = %.4f'%(1-np.exp(2*st['Phi'][0])/(r[0]/R[0])**2, 4*st['M']*np.trapezoid(dm[1:]/R[1:],R[1:]), np.exp(st['Phi'][0]), (r[0]/R[0])**2))
    t,Z=path(st['M'],F,W)
    np.save('Z.npy',np.c_[t,Z])
    for g in ('low','medium','high'):
        d=np.genfromtxt(g+'.csv',delimiter=',',names=True); s=(d['x']+16)*0.8+(d['y']+12)*0.6; lag=0.1*d['t']-s; th=np.interp(d['t'],t,Z)
        print('==',g,'distance behind the exact path: measured, predicted')
        for T in (4.8,14.4,24,48,96,192,288,384):
            i=np.argmin(abs(d['t']-T)); print('   t = %5.1f   %.4f   %.4f   %+.1f %%'%(d['t'][i],lag[i],th[i],100*(th[i]/lag[i]-1)))
        m=d['t']>=192; vm=np.polyfit(d['t'][m],s[m],1)[0]; vt=np.polyfit(d['t'][m],0.1*d['t'][m]-th[m],1)[0]
        print('   speed of a straight line through the second half: measured %.5f (%.2f %% low), predicted %.5f (%.2f %% low)'%(vm,100*(1-vm/0.1),vt,100*(1-vt/0.1)))
