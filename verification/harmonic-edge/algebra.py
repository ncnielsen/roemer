"""Checks the formulas of the outer edge on random numbers: what a change of the unknown second normal derivative does."""
import numpy as np
rng = np.random.default_rng(3)
E = np.einsum
eta = np.diag([-1., 1, 1, 1])
def sym(a): return 0.5*(a+np.swapaxes(a, -1, -2))
worst = np.zeros(6)
for trial in range(200):
    g = eta + 0.15*sym(rng.normal(size=(4, 4)))
    gi = np.linalg.inv(g)
    al = (-gi[0, 0])**-0.5; gam = np.linalg.inv(g[1:, 1:]); be = gam@g[0, 1:]
    t = np.array([1/al, *(-be/al)])
    x = rng.normal(size=3); nl = x/np.sqrt(x@gam@x); n = np.array([0, *(gam@nl)])
    ncov = g@n; tcov = g@t
    d, m = t+n, t-n; dl, ml = g@d, g@m
    P = g + np.outer(tcov, tcov) - np.outer(ncov, ncov); Pu = gi@P@gi; Pm = gi@P   # P^a_b
    dg = sym(rng.normal(size=(4, 4, 4)))*0.3                     # d_c g_ab
    dd = rng.normal(size=(4, 4, 4, 4)); dd = sym(dd); dd = 0.5*(dd+dd.transpose(1, 0, 2, 3))  # d_c d_e g_ab
    H = rng.normal(size=4)*.3; dH = rng.normal(size=(4, 4))*.3; r = 7.
    def Gam(dg): return 0.5*(E('bac->abc', dg)+E('cab->abc', dg)-E('abc->abc', dg))
    def C(): return H + E('bc,abc->a', gi, Gam(dg))
    def dC(dd):
        dgi = -E('bm,en,cmn->cbe', gi, gi, dg)
        dGam = 0.5*(E('cbae->cabe', dd)+E('ceab->cabe', dd)-E('cabe->cabe', dd))
        return dH + E('cbe,abe->ca', dgi, Gam(dg)) + E('be,cabe->ca', gi, dGam)
    def K(dd): return E('c,ca->a', d, dC(dd)) + C()/r
    def riem(dd):   # R_abcd = 1/2(d_b d_c g_ad + d_a d_d g_bc - d_a d_c g_bd - d_b d_d g_ac) + g(GG-GG)
        G = Gam(dg); Gu = E('ae,ebc->abc', gi, G)
        L = 0.5*(E('bcad->abcd', dd)+E('adbc->abcd', dd)-E('acbd->abcd', dd)-E('bdac->abcd', dd))
        return L + E('ebc,ead->abcd', G, Gu) - E('ebd,eac->abcd', G, Gu)
    def TT(a): 
        b = Pm.T@a@Pm; return b-0.5*P*np.sum(Pu*b)
    def U(dd): return TT(E('acbe,c,e->ab', riem(dd), d, d))
    k = K(dd); u = U(dd)
    Kd, Km, KA = k@d, k@m, Pm.T@k
    want = sym(rng.normal(size=(4, 4)))                         # the gauge part wanted of Delta
    Dd = want@d; Ddd, Ddm, DdA = Dd@d, Dd@m, Pm.T@Dd
    De = 0.25*(Ddd*np.outer(ml, ml)+Ddm*2*sym(np.outer(ml, dl))+2*Km*np.outer(dl, dl)) \
        - sym(np.outer(ml, DdA)) - sym(np.outer(dl, 2*KA)) + P*Kd + TT(2*u)
    bn = be@nl
    dy = De/(2*(1-bn/al)); dX = 0.5*al*(al+bn)*De
    nn = np.array([0, *nl]); dd2 = dd + E('c,e,ab->ceab', nn, nn, dy)
    dd2[0, 0] += dX
    res = [abs(K(dd2)).max(), abs(U(dd2)).max(), abs(E('ce,ceab->ab', gi, dd2-dd)).max(),
           abs(E('c,e,ceab->ab', d, d, dd2-dd)-De).max(), abs(De@d-Dd).max(), abs(E('c,e,ceab->ab', d, m, dd2-dd)).max()]
    worst = np.maximum(worst, res)
print("largest remainder: constraint %.1e, Weyl part %.1e, evolution equation %.1e, Delta %.1e, gauge part %.1e, dm part %.1e" % tuple(worst))
