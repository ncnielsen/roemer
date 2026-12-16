import os, sys, json, pickle; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
MS = 1e3 * TSUN
res = json.load(open(D + "results.json")); wave = pickle.load(open(D + "wave.pkl", "rb"))
cook = json.load(open(D + "cook_fig19_digitized.json"))
def gaps(x, y, g=0.1):
    x = np.array(x, float); y = np.array(y, float); i = np.where(np.diff(x) > g)[0] + 1
    return np.insert(x, i, np.nan), np.insert(y, i, np.nan)
C = {"n64": "#257de0", "n96": "#f47230", "n128": "#00b894"}
LAB = {"n64": "Roemer N=64 (0.375)", "n96": "Roemer N=96 (0.25)", "n128": "Roemer N=128 (0.1875)"}
PUB = {"GRA_N64": ("#333333", "--", "GR-Athena++ N=64 (digitized, Cook+23 Fig.19)"),
       "BAM_WENOZ": ("#888888", ":", "BAM WENOZ (digitized, Cook+23 Fig.19)"),
       "BAM_EFL": ("#888888", "-.", "BAM EFL (digitized, Cook+23 Fig.19)")}
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
                     "grid.color": "#e6e6e6", "grid.linewidth": 0.6})

# Fig 1: |h22| and Re h22 (r = 400), x in ms of retarded time
fig, ax = plt.subplots(2, 1, figsize=(10, 7), sharex=True)
for run in RUNS:
    w = wave[run]; x = w["u"] * MS; y = w["h"] / MBIN
    ax[0].plot(x, np.abs(y), color=C[run], lw=2, label=LAB[run])
    ax[1].plot(x, y.real, color=C[run], lw=1.3, label=LAB[run])
    um = res[run]["r400"]["u_mrg"] * MS
    for a in ax: a.axvline(um, color=C[run], lw=1, alpha=0.7)
for k, (c, ls, lab) in PUB.items():
    cu = cook["curves"][k]
    ax[0].plot(*gaps(cu["amp_ms"], cu["amp"]), ls, color=c, lw=1.3, label=lab)
    ax[0].axvline(cook["merger_ms"][k], color=c, ls=ls, lw=1)
for k in ["GRA_N96", "GRA_N128"]:
    ax[0].axvline(cook["merger_ms"][k], color="#333333", ls="--", lw=0.8, alpha=0.6)
ax[0].set_ylabel(r"$R|h_{22}|/M$"); ax[1].set_ylabel(r"$R\,\mathrm{Re}\,h_{22}/M$")
ax[1].set_xlabel(r"$u = t - r_*$ (ms), extraction r = 400")
ax[0].set_xlim(-0.5, 12); ax[0].set_ylim(0, 0.27)
ax[0].legend(fontsize=7.5, ncol=2, loc="upper left", frameon=False)
ax[0].set_title("BNS G2_I14vs14_D4R33_45km: (2,2) strain (FFI, $\\omega_0$ = 0.75 $\\omega_{22}(0)$); vertical lines = merger (peak of |h22|)", fontsize=9)
ax[1].set_xlim(-0.5, 12)
fig.tight_layout(); fig.savefig(D + "fig/h22_amp_re.png", dpi=150)
# zoom on merger
ax[0].set_xlim(6, 9.5); ax[1].set_xlim(6, 9.5); fig.savefig(D + "fig/h22_amp_re_zoom.png", dpi=150)

# Fig 2: frequency
fig, ax = plt.subplots(figsize=(10, 4))
for run in RUNS:
    w = wave[run]; cs = CubicSpline(w["u"], w["ph"])
    uu = np.arange(w["u"][0] + 20, w["u"][-1] - 20, 2.0)
    ax.plot(uu * MS, cs.derivative()(uu) * MBIN, color=C[run], lw=1.6, label=LAB[run])
    ax.axvline(res[run]["r400"]["u_mrg"] * MS, color=C[run], lw=1, alpha=0.7)
for k, (c, ls, lab) in PUB.items():
    cu = cook["curves"][k]; ax.plot(*gaps(cu["freq_ms"], cu["Momega"]), ls, color=c, lw=1.0, label=lab)
ax.axhline(0.1292, color="#555555", lw=0.8)
ax.text(0.1, 0.133, r"Bernuzzi+15 fit $M\omega_{22}^{mrg}(\kappa_2^T=183.2)$ = 0.129", fontsize=8, color="#555555")
ax.set_xlim(-0.5, 12); ax.set_ylim(0, 0.45); ax.set_xlabel("u (ms)"); ax.set_ylabel(r"$M\omega_{22}$ (M = 3.0297)")
ax.legend(fontsize=7.5, ncol=2, frameon=False, loc="upper left"); fig.tight_layout(); fig.savefig(D + "fig/omega22.png", dpi=150)

# Fig 3: phase differences
z = np.load(D + "dphi.npz"); umrg = res["u_mrg_first"]
fig, ax = plt.subplots(1, 2, figsize=(12, 4.2))
for lab, ls in [("r400", "-"), ("ext", "--")]:
    u = z[f"{lab}_u"]; k = u <= umrg + 200
    ax[0].plot(u[k] * MS, z[f"{lab}_d64_96"][k], ls, color=C["n96"], lw=1.6, label=f"N64 - N96 ({lab})")
    ax[0].plot(u[k] * MS, z[f"{lab}_d96_128"][k], ls, color=C["n128"], lw=1.6, label=f"N96 - N128 ({lab})")
    ax[0].plot(u[k] * MS, z[f"{lab}_d64_128"][k], ls, color=C["n64"], lw=1.2, label=f"N64 - N128 ({lab})")
for run in RUNS: ax[0].axvline(res[run]["r400"]["u_mrg"] * MS, color=C[run], lw=0.8, alpha=0.7)
ax[0].axhline(0, color="#999999", lw=0.8)
ax[0].set_xlabel("u (ms)"); ax[0].set_ylabel(r"$\Delta\phi_{22}$ (rad), no alignment"); ax[0].legend(fontsize=7.5, frameon=False)
ax[0].set_title("Phase differences between resolutions (to merger + 200 M)", fontsize=9)
# Cook-style test: |N64-N96| vs Q_p |N64-N128|
u = z["r400_u"]; k = u <= umrg
ax[1].semilogy(u[k] * MS, np.abs(z["r400_d64_96"][k]), color=C["n96"], lw=1.6, label="|N64 - N96|")
ax[1].semilogy(u[k] * MS, np.abs(z["r400_d96_128"][k]), color=C["n128"], lw=1.6, label="|N96 - N128|")
for p, ls in [(1, ":"), (2, "--")]:
    q = res["Q_cook"][str(p)]
    ax[1].semilogy(u[k] * MS, q * np.abs(z["r400_d64_128"][k]), ls, color=C["n64"], lw=1.2, label=f"|N64 - N128| x Q{p} (= {q:.3f}, Cook eq.26)")
ax[1].set_ylim(1e-4, 3); ax[1].set_xlabel("u (ms)"); ax[1].set_ylabel(r"$|\Delta\phi_{22}|$ (rad), r = 400")
ax[1].legend(fontsize=7.5, frameon=False); ax[1].set_title("Self-convergence test as Cook+23 Fig.19 bottom (2nd order: dashed would overlay |N64-N96|)", fontsize=8)
fig.tight_layout(); fig.savefig(D + "fig/dphi.png", dpi=150)

# Fig 4: rest mass and constraints
fig, ax = plt.subplots(1, 2, figsize=(12, 4))
for run in RUNS:
    f = load(run); fl = f["fluid"]; t = fl["t"][:]; m = fl["rest_mass"][:]; k = t <= 2500
    ax[0].plot(t[k] * MS, (m[k] - m[0]) / m[0], color=C[run], lw=1.6, label=LAB[run])
    c = f["constraints"]; tc = c["t"][:]; k = tc <= 2500
    ax[1].semilogy(tc[k] * MS, c["H_rms"][k], color=C[run], lw=1.6, label=LAB[run] + " H")
    ax[1].semilogy(tc[k] * MS, c["M_rms"][k], "--", color=C[run], lw=1.2, label=LAB[run] + " M")
    for a in ax: a.axvline(res[run]["r400"]["u_mrg"] * MS, color=C[run], lw=0.8, alpha=0.6)
ax[0].set_xlabel("t (ms)"); ax[0].set_ylabel(r"$M_b(t)/M_b(0) - 1$"); ax[0].legend(fontsize=8, frameon=False)
ax[0].set_title("Rest mass (Cook+23 Fig.17: ~1e-7 to merger)", fontsize=9)
ax[1].set_xlabel("t (ms)"); ax[1].set_ylabel("rms constraint on the common region"); ax[1].legend(fontsize=7, frameon=False, ncol=2)
fig.tight_layout(); fig.savefig(D + "fig/restmass_constraints.png", dpi=150)
print("done")
