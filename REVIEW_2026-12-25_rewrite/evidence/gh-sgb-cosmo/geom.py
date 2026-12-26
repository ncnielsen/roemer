# Own geometry at one point from the jet of the metric (no line of the project's code): numpy, exact up to rounding.
# Index convention: dg[c,a,b] = d_c g_ab, ddg[c,d,a,b] = d_c d_d g_ab.
import numpy as np
def inv_and_d(g, dg):
    gi = np.linalg.inv(g)
    dgi = -np.einsum('am,cmn,nb->cab', gi, dg, gi)
    return gi, dgi
def christoffel(g, dg, ddg):
    gi, dgi = inv_and_d(g, dg)
    # Gl[d,b,c] = 1/2 (d_b g_dc + d_c g_db - d_d g_bc)
    Gl = 0.5*(np.einsum('bdc->dbc', dg) + np.einsum('cdb->dbc', dg) - dg)
    # d_e Gl[d,b,c]
    dGl = 0.5*(np.einsum('ebdc->edbc', ddg) + np.einsum('ecdb->edbc', ddg) - ddg)
    G = np.einsum('ad,dbc->abc', gi, Gl)
    dG = np.einsum('ead,dbc->eabc', dgi, Gl) + np.einsum('ad,edbc->eabc', gi, dGl)
    return gi, dgi, Gl, dGl, G, dG
def riemann(G, dG):
    # R^a_bcd = d_c G^a_bd - d_d G^a_bc + G^a_ce G^e_bd - G^a_de G^e_bc
    R = np.einsum('cabd->abcd', dG) - np.einsum('dabc->abcd', dG) + np.einsum('ace,ebd->abcd', G, G) - np.einsum('ade,ebc->abcd', G, G)
    return R
def ricci(R):
    return np.einsum('abad->bd', R)
