# own TOV integration: independent variable h = ln(specific enthalpy), 0 at the surface (Lindblom's form), DOP853
import sys; sys.path.insert(0, sys.argv[1])
import numpy as np
from scipy.integrate import solve_ivp
def star(K, G, rc):
    e_of = lambda h: (lambda r: (r, K*r**G, r + K*r**G/(G-1)))((max(np.expm1(h), 0)*(G-1)/(K*G))**(1/(G-1)))
    hc = np.log1p(K*G/(G-1)*rc**(G-1)); _, pc, ec = e_of(hc)
    # start: r^2 = 3 (hc-h) / (2 pi (e+3p))
    h0 = hc*(1-1e-8); r0 = np.sqrt(3*(hc-h0)/(2*np.pi*(ec+3*pc)))
    y0 = [r0, 4/3*np.pi*ec*r0**3, 4/3*np.pi*rc*r0**3, 0.0]
    def f(h, y):
        r, m, m0, L = y; rho, p, e = e_of(h)
        dr = -r*(r-2*m)/(m+4*np.pi*r**3*p); s = np.sqrt(1-2*m/r)
        return [dr, 4*np.pi*r*r*e*dr, 4*np.pi*r*r*rho/s*dr, (1/s-1)/r*dr]
    o = solve_ivp(f, [h0, 0], y0, method='DOP853', rtol=1e-12, atol=[1e-13, 1e-15, 1e-15, 1e-14]); R, M, M0, L = o.y[:, -1]
    Riso = 0.5*(R-M+np.sqrt(R*R-2*M*R)); a = np.sqrt(1-2*M/R)*np.exp(-hc); psi4 = (np.exp(L)*R/Riso)**2  # (r/rbar)^2 at 0
    return M, R, Riso, M0, a, psi4
for K, G, rc in [(100,2,1.28e-3),(100,2,3.182e-3),(100,2,7.993e-3),(100,2,1e-5),(30000,2.75,9e-4),(4.5,5/3,1e-3),(0.6,4/3,1e-6)]:
    print(f'{K} {G:.10g} {rc:g} | ' + ' '.join(f'{v:.9f}' for v in star(K, G, rc)))
