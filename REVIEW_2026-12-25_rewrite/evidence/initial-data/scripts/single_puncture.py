# independent axisymmetric solve of one Bowen-York puncture (Chebyshev in x=(r-a)/(r+a), Legendre in cos theta), Newton
import sys; sys.path.insert(0, sys.argv[1])
import numpy as np
from numpy.polynomial import legendre as L, chebyshev as C
def cheb(N):
    x = np.cos(np.pi*np.arange(N+1)/N); c = np.hstack([2, np.ones(N-1), 2])*(-1)**np.arange(N+1)
    X = np.tile(x, (N+1,1)).T; dX = X-X.T; D = np.outer(c, 1/c)/(dX+np.eye(N+1)); D -= np.diag(D.sum(1)); return D, x
def solve(m, S=0.0, P=0.0, N=70, nl=10, a=None):
    a = a or max(m/2, 0.5*np.sqrt(abs(S)), 0.5*abs(P))
    D, x = cheb(N); D2 = D@D
    mu, w = L.leggauss(2*nl+4)
    ls = np.arange(0, 2*nl, 2)
    Pl = np.array([L.legval(mu, np.eye(2*nl)[l]) for l in ls])  # (nl, nmu)
    proj = Pl*w*(2*ls+1)[:,None]/2
    with np.errstate(divide='ignore', invalid='ignore'):
        r = a*(1+x)/(1-x)
    # r^2 u_rr + 2 r u_r in x: r d/dr = (1-x^2)/2 d/dx ;  r^2 u_rr + 2 r u_r = (r d/dr)^2 u + r d/dr u
    q = (1-x**2)/2; T = np.diag(q)@D; R = T@T+T
    n = N+1
    u = np.zeros((nl, n))
    # source r^2 * AA/8 * psi^-7 with psi = (r + m/2 + r u)/r: r^2 AA psi^-7 /8
    def src(uu):
        U = Pl.T@uu  # (nmu, n)
        F = np.zeros_like(U); J = np.zeros_like(U)
        i = (x<1-1e-14)&(x>-1+1e-14)
        rr = r[i]; g = rr + m/2 + rr*U[:,i]
        ang = 18*S**2*(1-mu**2)[:,None]*rr**(-6.) + 4.5*P**2*(1+2*mu**2)[:,None]*rr**(-4.)
        F[:,i] = rr**2*ang/8*rr**7*g**-7.; J[:,i] = rr**2*ang/8*rr**7*(-7)*g**-8.*rr
        return F, J
    hist = []
    for it in range(60):
        F, J = src(u)
        res = np.array([R@u[k]-ls[k]*(ls[k]+1)*u[k] for k in range(nl)]) + proj@F
        M = np.zeros((nl*n, nl*n))
        for k in range(nl):
            M[k*n:(k+1)*n, k*n:(k+1)*n] += R-ls[k]*(ls[k]+1)*np.eye(n)
            for j in range(nl):
                M[k*n:(k+1)*n, j*n:(j+1)*n] += np.diag((proj[k][:,None]*J*Pl[j][:,None]).sum(0))
        b = -res
        for k in range(nl):
            # infinity (index 0): u = 0; r = 0 (index N): l=0: du/dx = 0; l>0: u = 0
            M[k*n, :] = 0; M[k*n, k*n] = 1; b[k,0] = -u[k,0]
            M[k*n+N, :] = 0
            if ls[k]==0: M[k*n+N, k*n:(k+1)*n] = D[N]; b[k,N] = -(D[N]@u[k])
            else: M[k*n+N, k*n+N] = 1; b[k,N] = -u[k,N]
        du = np.linalg.solve(M, b.ravel()).reshape(nl, n)
        # damping: keep psi positive
        s = 1.0
        while True:
            U = Pl.T@(u+s*du); ok = np.all((r[1:-1]+m/2+r[1:-1]*U[:,1:-1])>0)
            if ok or s<1e-6: break
            s/=2
        u += s*du; hist.append(abs(du).max())
        if hist[-1] < 1e-13: break
    # u_0 -> (M-m)/(2r): r = a(1+x)/(1-x): u0 ~ -(1-x) u0'(1), 1/r ~ (1-x)/(2a) -> M-m = -4a u0'(x=1)
    M_adm = m - 4*a*(D[0]@u[0]); return M_adm, u[0,N], len(hist)
if __name__ == '__main__':
    for S in [0.5, 1, 5, 20, 40, 100, 1000]:
        o = [solve(1.0, S=S, N=N, nl=nl) for N, nl in [(50,8),(80,14)]]
        print('S', S, 'M_ADM', [f'{v[0]:.10f}' for v in o], 'J/M^2', f'{S/o[1][0]**2:.6f}', 'steps', o[1][2])
    for P in [0.02, 1, 5]:
        o = [solve(1.0, P=P, N=N, nl=nl) for N, nl in [(50,8),(90,12)]]
        print('P', P, 'M_ADM', [f'{v[0]:.10f}' for v in o], 'puncture mass', f'{1+o[1][1]:.8f}', 'steps', o[1][2])
