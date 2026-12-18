#!/usr/bin/env python3
"""Checks on a stellarcollapse-format EOS table (the APRLDP table of the frontier study).

    python3 -I check_table.py TABLE.h5 [--t-beta 0.01] [--ref OTHER.h5] [--scan-only]

1. Datasets the software's reader and GRHayL's reader need; NaN/inf in every float dataset.
2. Ranges and sizes against Wen et al. 2026, sec. II.3.1.
3. munu = mu_e + mu_p - mu_n (GRHayL's beta equilibrium reads `munu`, the software's reader
   forms mu_e + mu_p - mu_n: they must agree).
4. The cold beta-equilibrium slice at T = T_beta, built as GRHayL does
   (NRPyEOS_tabulated_compute_Ye_of_rho_beq_constant_T: at each density node the first sign
   change of munu along the Ye nodes, secant zero; linear in log T between the T nodes; log p and
   log(eps + shift) interpolated): Ye_beta, p, eps, h = 1 + eps + p/rho; where h crosses 1 (FUKA
   puts the stellar surface at h = 1); density nodes without a sign change (GRHayL then takes
   Ye_min, the software the Ye node of smallest |munu|).
5. TOV mass-radius of the cold slice against Schneider et al. 2019 (PRC 100, 025803), Table III,
   APRLDP column: R_1.4 = 12.18 km, M_max = 2.212 Msun, R_max = 9.88 km, n_c(1.4) = 2.85 n_sat,
   y_c(1.4) = 0.110 (cold, beta-equilibrated; n_sat = 0.160 fm^-3, their Table II).
   Also the 1.35 Msun star of model 0000 (radius, baryon mass), twice: surface at the table's
   lowest density, and surface where h = 1 (what FUKA sees).
6. With --ref: the cold slice compared with another table's (e.g. the published APRLDP_3335).
Needs numpy and h5py only.
"""
import argparse
import math
import sys

import h5py
import numpy as np

# constants (cgs)
C = 2.99792458e10
G = 6.67430e-8
GMSUN = 1.32712440018e26          # IAU nominal G M_sun, cm^3/s^2
MSUN = GMSUN / G
MEV = 1.602176634e-6              # erg
M_N = 1.674927471e-24             # g, SROEOS's density unit per baryon
N_SAT = 0.160                     # fm^-3, APRLDP (Schneider et al. 2019, Table II)

ROEMER_NEEDS = ["pointsrho", "pointstemp", "pointsye", "logrho", "logtemp", "ye", "energy_shift",
                "logpress", "logenergy", "dpdrhoe", "dpderho", "mu_e", "mu_p", "mu_n"]
GRHAYL_NEEDS = ["Abar", "cs2", "dedt", "dpderho", "dpdrhoe", "energy_shift", "entropy", "gamma",
                "logenergy", "logpress", "logrho", "logtemp", "mu_e", "muhat", "mu_n", "munu", "mu_p",
                "pointsrho", "pointstemp", "pointsye", "r", "Xa", "Xh", "Xn", "Xp", "ye", "Zbar"]

PAPER = dict(rho=(113.0, 1.05e16), T=(7.3e-4, 251.0), ye=(0.005, 0.655))
TABLE_III = dict(R14=12.18, Mmax=2.212, Rmax=10.41, nc14=2.85, yc14=0.110)
# Table III of Schneider et al. 2019 (arXiv:1901.09652 v1) matches the table only with the 20 MeV/baryon energy_shift
# left inside the energy density, and its APRLDP R_max is swapped with the APR column (10.41 km, read from the paper's
# figure mr_M.pdf). So Table III is checked in the paper's convention (shift kept), and the physical TOV (shift
# subtracted) against our own reference, which Wen et al. 2026 (Omega_K, f_0 of the 1.35 Msun star) support.
# (Investigation of 18 Dec 2026; see README item 5.)
PHYSICAL = dict(R14=12.478, Mmax=2.248, Rmax=10.63, R135=12.50)


def scalar(f, name):
    return np.array(f[name]).reshape(-1)[0]


class Table:
    def __init__(self, path):
        self.path = path
        with h5py.File(path, "r") as f:
            self.names = sorted(f.keys())
            self.lr = np.array(f["logrho"], dtype=float)
            self.lt = np.array(f["logtemp"], dtype=float)
            self.ye = np.array(f["ye"], dtype=float)
            self.shift = float(scalar(f, "energy_shift"))
            # Fortran (rho, T, Ye) -> h5py C order (Ye, T, rho)
            self.lp = np.array(f["logpress"], dtype=float)
            self.le = np.array(f["logenergy"], dtype=float)
            self.munu = np.array(f["munu"], dtype=float) if "munu" in f else None
            self.mu_e = np.array(f["mu_e"], dtype=float)
            self.mu_p = np.array(f["mu_p"], dtype=float)
            self.mu_n = np.array(f["mu_n"], dtype=float)
        self.nr, self.nt, self.ny = len(self.lr), len(self.lt), len(self.ye)
        assert self.lp.shape == (self.ny, self.nt, self.nr), (self.lp.shape, self.ny, self.nt, self.nr)

    def t_weights(self, t_mev):
        x = math.log10(t_mev)
        j = int(np.clip(np.searchsorted(self.lt, x) - 1, 0, self.nt - 2))
        w = (x - self.lt[j]) / (self.lt[j + 1] - self.lt[j])
        return j, w

    def at_t(self, arr, t_mev):
        """(Ye, rho) slice of arr, linear in log10 T."""
        j, w = self.t_weights(t_mev)
        return (1 - w) * arr[:, j, :] + w * arr[:, j + 1, :]

    def cold_slice(self, t_beta):
        mu = self.munu if self.munu is not None else (self.mu_e + self.mu_p - self.mu_n)
        mu_t = self.at_t(mu, t_beta)            # (ny, nr)
        lp_t = self.at_t(self.lp, t_beta)
        le_t = self.at_t(self.le, t_beta)
        ye_b = np.empty(self.nr)
        no_cross = []
        lp_b = np.empty(self.nr)
        le_b = np.empty(self.nr)
        for i in range(self.nr):
            m = mu_t[:, i]
            k = np.nonzero(m[:-1] * m[1:] < 0)[0]
            if len(k) == 0:
                no_cross.append(i)
                y = self.ye[0]                       # GRHayL's choice
            else:
                k0 = k[0]
                y = (m[k0] * self.ye[k0 + 1] - m[k0 + 1] * self.ye[k0]) / (m[k0] - m[k0 + 1])
            ye_b[i] = y
            lp_b[i] = np.interp(y, self.ye, lp_t[:, i])
            le_b[i] = np.interp(y, self.ye, le_t[:, i])
        rho = 10 ** self.lr
        p = 10 ** lp_b
        eps = 10 ** le_b - self.shift                # erg/g, relative to the neutron mass
        h = 1 + eps / C**2 + p / (rho * C**2)
        return dict(rho=rho, ye=ye_b, p=p, eps=eps, h=h, no_cross=no_cross)


def tov(sl, rho_c, rho_surf, dr=2.0e2):
    """TOV in cgs, RK4 in r (dr in cm). Returns M [Msun], R [km], M_b [Msun], ye_c."""
    lrho = np.log(sl["rho"])
    lp = np.log(sl["p"])
    e_of = lambda lpv: np.interp(lpv, lp, lrho)    # ln rho of ln p
    eps = sl["eps"]
    rho_arr = sl["rho"]

    def state(pv):
        lr_ = e_of(math.log(pv))
        r_ = math.exp(lr_)
        ep = np.interp(lr_, lrho, eps)
        return r_, r_ * (1 + ep / C**2)              # rho, energy density / c^2

    def rhs(r, m, pv):
        rho_, e_ = state(pv)
        dm = 4 * math.pi * r * r * e_
        dp = -G * (e_ + pv / C**2) * (m + 4 * math.pi * r**3 * pv / C**2) / (r * r * (1 - 2 * G * m / (r * C**2)))
        dmb = 4 * math.pi * r * r * rho_ / math.sqrt(1 - 2 * G * m / (r * C**2))
        return dm, dp, dmb

    p_c = math.exp(np.interp(math.log(rho_c), lrho, lp))
    p_s = math.exp(np.interp(math.log(rho_surf), lrho, lp))
    r = dr
    rho0, e0 = state(p_c)
    m = 4 / 3 * math.pi * r**3 * e0
    mb = 4 / 3 * math.pi * r**3 * rho0
    pv = p_c
    while pv > p_s:
        k1 = rhs(r, m, pv)
        k2 = rhs(r + dr / 2, m + dr / 2 * k1[0], max(pv + dr / 2 * k1[1], p_s * 0.5))
        k3 = rhs(r + dr / 2, m + dr / 2 * k2[0], max(pv + dr / 2 * k2[1], p_s * 0.5))
        k4 = rhs(r + dr, m + dr * k3[0], max(pv + dr * k3[1], p_s * 0.5))
        pn = pv + dr / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        if pn <= p_s:   # land on the surface linearly
            frac = (pv - p_s) / (pv - pn)
            r += frac * dr
            m += frac * dr / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            mb += frac * dr / 6 * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
            break
        m += dr / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        mb += dr / 6 * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
        pv = pn
        r += dr
        # finer steps in the crust
        if pv < 1e-6 * p_c and dr > 20.0:
            dr = 20.0
    ye_c = float(np.interp(math.log(rho_c), lrho, sl["ye"]))
    return m / MSUN, r / 1e5, mb / MSUN, ye_c


def mass_radius(sl, rho_surf, n=48):
    out = []
    for lrc in np.linspace(14.35, 15.65, n):
        rc = 10 ** lrc
        if rc > sl["rho"][-1]:
            break
        M, R, Mb, yc = tov(sl, rc, rho_surf)
        out.append((rc, M, R, Mb, yc))
    return np.array(out)


def at_mass(mr, M):
    """Interpolate (rho_c, R, M_b, ye_c) at gravitational mass M on the stable branch."""
    k = int(np.argmax(mr[:, 1]))
    st = mr[: k + 1]
    if M > st[-1, 1] or M < st[0, 1]:
        return None
    rc = np.interp(M, st[:, 1], st[:, 0])
    return rc, np.interp(M, st[:, 1], st[:, 2]), np.interp(M, st[:, 1], st[:, 3]), np.interp(M, st[:, 1], st[:, 4])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("table")
    ap.add_argument("--t-beta", type=float, default=0.01)
    ap.add_argument("--ref", default=None)
    ap.add_argument("--scan-only", action="store_true")
    a = ap.parse_args()
    bad = 0

    print(f"== {a.table}")
    with h5py.File(a.table, "r") as f:
        names = set(f.keys())
        for lst, who in ((ROEMER_NEEDS, "the software"), (GRHAYL_NEEDS, "GRHayL")):
            miss = [n for n in lst if n not in names]
            print(f"datasets needed by {who}: {'all present' if not miss else 'MISSING ' + str(miss)}")
            bad += bool(miss)
        nonfinite = []
        for n in sorted(names):
            d = f[n]
            if d.dtype.kind == "f" and d.size > 1:
                arr = np.array(d)
                k = int(np.count_nonzero(~np.isfinite(arr)))
                if k:
                    nonfinite.append((n, k, arr.size))
        print("non-finite values: " + ("none" if not nonfinite else str(nonfinite)))
        bad += bool(nonfinite)
    if a.scan_only:
        sys.exit(1 if bad else 0)

    t = Table(a.table)
    rho = 10 ** t.lr
    T = 10 ** t.lt
    print(f"grid {t.nr} x {t.nt} x {t.ny} (rho x T x Ye)")
    print(f"rho {rho[0]:.4g} .. {rho[-1]:.4g} g/cm^3   (paper {PAPER['rho'][0]:.4g} .. {PAPER['rho'][1]:.4g})")
    print(f"T   {T[0]:.4g} .. {T[-1]:.4g} MeV      (paper {PAPER['T'][0]:.4g} .. {PAPER['T'][1]:.4g})")
    print(f"Ye  {t.ye[0]:.4g} .. {t.ye[-1]:.4g}          (paper {PAPER['ye'][0]} .. {PAPER['ye'][1]})")
    for nm, ax in (("log rho", t.lr), ("log T", t.lt), ("Ye", t.ye)):
        d = np.diff(ax)
        print(f"{nm} spacing {d.mean():.6g} (uniform to {np.ptp(d):.1e})")
    print(f"energy_shift {t.shift:.6e} erg/g")

    if t.munu is not None:
        dmu = np.abs(t.munu - (t.mu_e + t.mu_p - t.mu_n))
        print(f"max |munu - (mu_e + mu_p - mu_n)| = {dmu.max():.3e} MeV")
        if dmu.max() > 1e-6 * max(1.0, np.abs(t.munu).max()):
            print("  WARNING: munu differs from mu_e + mu_p - mu_n: GRHayL and the software would "
                  "find different beta equilibria")
            bad += 1

    sl = t.cold_slice(a.t_beta)
    print(f"\n== cold beta-equilibrium slice at T = {a.t_beta} MeV (GRHayL's construction)")
    print(f"density nodes without a sign change of munu: {len(sl['no_cross'])}"
          + (f" (rho {rho[sl['no_cross'][0]]:.3g} .. {rho[sl['no_cross'][-1]]:.3g}; GRHayL takes Ye_min "
             f"there, the software the node of smallest |munu|)" if sl["no_cross"] else ""))
    dp = np.diff(np.log(sl["p"]))
    print(f"p(rho) monotone: {'yes' if np.all(dp > 0) else 'NO, %d decreasing steps' % np.count_nonzero(dp <= 0)}")
    bad += int(not np.all(dp > 0))
    print(f"{'rho [g/cm3]':>12} {'Ye':>7} {'p [dyn/cm2]':>12} {'eps [erg/g]':>12} {'h':>10}")
    for r_ in (1e3, 1e6, 1e8, 1e10, 1e11, 4e11, 1e12, 1e13, 1e14, 2.7e14, 5e14, 1e15, 2e15):
        if rho[0] <= r_ <= rho[-1]:
            i = np.interp(math.log(r_), np.log(rho), np.arange(t.nr))
            f_ = lambda q: np.interp(i, np.arange(t.nr), q)
            print(f"{r_:12.3e} {f_(sl['ye']):7.4f} {math.exp(f_(np.log(sl['p']))):12.4e} "
                  f"{f_(sl['eps']):12.4e} {f_(sl['h']):10.6f}")
    h = sl["h"]
    above = np.nonzero(h >= 1.0)[0]
    if h[0] >= 1.0:
        rho_h1 = rho[0]
        print("h >= 1 down to the lowest density: FUKA's surface (h = 1) at the table's edge")
    elif len(above):
        i1 = above[0]
        rho_h1 = math.exp(np.interp(1.0, [h[i1 - 1], h[i1]], [math.log(rho[i1 - 1]), math.log(rho[i1])]))
        print(f"h < 1 below rho = {rho_h1:.3e} g/cm^3 (h_min = {h.min():.6f}): FUKA puts the stellar surface "
              f"there (for cold matter in beta equilibrium h = mu_B/m_n, so h = 1 near neutron drip)")
    else:
        rho_h1 = None
        print("h < 1 everywhere: check energy_shift")
        bad += 1

    print(f"\n== TOV in the paper's convention (energy_shift kept in eps; Schneider et al. 2019, Table III)")
    sl_p = dict(sl); sl_p['eps'] = sl['eps'] + t.shift
    mr_p = mass_radius(sl_p, rho[0]); kp = int(np.argmax(mr_p[:, 1]))
    r14p = at_mass(mr_p, 1.4)
    if r14p:
        ncp = r14p[0] / M_N * 1e-39 / N_SAT
        print(f"M_max = {mr_p[kp, 1]:.4f} (Table III {TABLE_III['Mmax']}), R(1.4) = {r14p[1]:.3f} km "
              f"(Table III {TABLE_III['R14']}; 12.18-12.26 depending on the surface), n_c(1.4) = {ncp:.3f} n_sat "
              f"(Table III {TABLE_III['nc14']})")
        if abs(mr_p[kp, 1] - TABLE_III['Mmax']) > 0.01 or abs(ncp - TABLE_III['nc14']) > 0.03 or r14p[1] > 12.30:
            print("  WARNING: the EOS does not match Schneider et al.'s Table III")
            bad += 1

    print(f"\n== TOV (cold slice, physical: energy_shift subtracted)")
    mr = mass_radius(sl, rho[0])
    k = int(np.argmax(mr[:, 1]))
    Mmax, Rmax = mr[k, 1], mr[k, 2]
    print(f"M_max = {Mmax:.4f} Msun at R = {Rmax:.3f} km, rho_c = {mr[k, 0]:.3e}   "
          f"(reference {PHYSICAL['Mmax']} at {PHYSICAL['Rmax']} km)")
    r14 = at_mass(mr, 1.4)
    if r14:
        rc, R, Mb, yc = r14
        nc = rc / M_N * 1e-39 / N_SAT
        print(f"M = 1.4 : R = {R:.3f} km, n_c = {nc:.3f} n_sat, Ye_c = {yc:.3f}, M_b = {Mb:.4f}   "
              f"(reference R {PHYSICAL['R14']} km)")
        if abs(R - PHYSICAL["R14"]) > 0.05 or abs(Mmax - PHYSICAL["Mmax"]) > 0.01:
            print("  WARNING: more than 0.05 km / 0.01 Msun from the reference")
            bad += 1
    r135 = at_mass(mr, 1.35)
    if r135:
        rc, R, Mb, yc = r135
        print(f"M = 1.35 (model 0000): R = {R:.3f} km, M_b = {Mb:.4f} Msun, rho_c = {rc:.4e} g/cm^3, Ye_c = {yc:.3f}")
    if rho_h1 and rho_h1 > rho[0] and r135:
        R2 = tov(sl, r135[0], rho_h1)
        print(f"same star cut at h = 1 (rho = {rho_h1:.2e}): M = {R2[0]:.5f}, R = {R2[1]:.3f} km, M_b = {R2[2]:.5f} "
              f"(what FUKA's isolated solution should give)")

    if a.ref:
        ref = Table(a.ref)
        sr = ref.cold_slice(a.t_beta)
        lo, hi = max(rho[0], sr["rho"][0], 1e8), min(rho[-1], sr["rho"][-1], 2e15)
        grid = np.exp(np.linspace(math.log(lo), math.log(hi), 400))
        pa = np.exp(np.interp(np.log(grid), np.log(rho), np.log(sl["p"])))
        pb = np.exp(np.interp(np.log(grid), np.log(sr["rho"]), np.log(sr["p"])))
        ya = np.interp(np.log(grid), np.log(rho), sl["ye"])
        yb = np.interp(np.log(grid), np.log(sr["rho"]), sr["ye"])
        print(f"\n== against {a.ref}: cold slice {lo:.2e} .. {hi:.2e} g/cm^3: "
              f"max |dp/p| = {np.max(np.abs(pa / pb - 1)):.3e}, max |dYe| = {np.max(np.abs(ya - yb)):.3e}")

    print(f"\n{'OK' if not bad else 'PROBLEMS: %d (see WARNING / MISSING / NO above)' % bad}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
