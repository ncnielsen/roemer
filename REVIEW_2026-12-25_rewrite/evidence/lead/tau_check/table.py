"""A nuclear-type table in the stellarcollapse.org layout, from closed forms, written without any code of the project.

cold part: p = K rho^2, eps = K rho (K = 100, code units); thermal part: eps_th = a T (1 + Ye), p_th = 0.75 rho eps_th.
The specific energy is lowered by the constant BIND, as the binding energy of nuclei lowers it in a real table. A constant
in eps changes neither the pressure nor the first law (d eps = p/rho^2 d rho); it only moves the zero of the energy.
usage: table.py OUT.h5 BIND
"""
import sys
import numpy as np, h5py
out, bind = sys.argv[1], float(sys.argv[2])
C = 2.99792458e10; G_MSUN = 1.32712440018e26; MSUN = float(sys.argv[3]) if len(sys.argv) > 3 else 1.98847e33
L = G_MSUN / C**2; RHO = MSUN / L**3
K, A = 100.0, 1e-3
nr, nt, ny = 961, 21, 9
rho = np.exp(np.linspace(np.log(1e-14), np.log(1e-2), nr)); T = np.exp(np.linspace(np.log(1e-3), np.log(100.0), nt)); ye = np.linspace(0.01, 0.6, ny)
Y, TT, R = np.meshgrid(ye, T, rho, indexing="ij")            # the file's order: Ye slowest, rho fastest
eth = A * TT * (1 + Y)
p = K * R**2 + 0.75 * R * eth
eps = K * R + eth - bind
chi = 2 * K * R + 0.75 * eth - 0.75 * K * R                    # dp/drho at fixed eps
kappa = 0.75 * R                                               # dp/deps at fixed rho
shift = bind + 1e-6
munu = Y - (0.05 + 0.2 * R / (R + 1e-3))
with h5py.File(out, "w") as f:
    f["pointsrho"] = np.array([nr], "i4"); f["pointstemp"] = np.array([nt], "i4"); f["pointsye"] = np.array([ny], "i4")
    f["logrho"] = np.log10(rho * RHO); f["logtemp"] = np.log10(T); f["ye"] = ye
    f["energy_shift"] = np.array([shift * C**2])
    for name, a in dict(logpress=np.log10(p * RHO * C**2), logenergy=np.log10((eps + shift) * C**2), dpdrhoe=chi * C**2,
                        dpderho=kappa * RHO, mu_e=munu, mu_p=0 * munu, mu_n=0 * munu, Xn=1 - Y, Xp=Y).items():
        f.create_dataset(name, data=a)
print(out, "bind", bind, "MeV per baryon", bind * 931.494, "eps at 1e-5, cold:", K * 1e-5 + 1e-5 * A - bind)
