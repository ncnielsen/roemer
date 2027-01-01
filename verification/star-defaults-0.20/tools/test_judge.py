#!/usr/bin/env python3
"""Tries judge.py on made-up outputs: a set that must pass, and sets with one fault each that must be missed for that fault alone.

    python3 test_judge.py"""
import math
import os
import sys
import tempfile

import h5py
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import judge as J

MS = 4.925490947e-3
GOOD = {
    "default": dict(mass=0.006, rest=1e-5, first=55.0, loss=0.20, mrest=3e-5, rho=0.05, time=(8.30, 8.10), amp=0.228, H=1.0e-4, brest=3e-4),
    "kept": dict(mass=0.005, rest=1e-6, first=54.0, loss=0.10, mrest=1e-7, rho=0.02, time=(8.20, 8.00), amp=0.229, H=0.9e-4, brest=1e-6),
}


def write(path, series, result="completed to t = 1", log="== x: completed in 100 s, x.h5\n"):
    with h5py.File(path + ".h5", "w") as f:
        for s, cols in series.items():
            for c, v in cols.items():
                f[f"{s}/{c}"] = v
        f.attrs["result"] = np.bytes_(result)
    open(path + ".log", "w").write(log)


def collapse(path, v, **k):
    t = np.arange(0.0, 81.0)
    m = np.where(t >= v["first"], J.STAR * (1 + v["mass"] * (1 - np.exp(-np.clip(t - v["first"], 0, 300)))), np.nan)
    out = np.where(t >= v["first"], 1.5 * np.exp(-2 * np.clip(t - v["first"], 0, 300)), np.nan)
    write(path, {"horizon": dict(t=t, M_irr=m, rest_mass_outside=out), "fluid": dict(t=t, rest_mass=1.5354 * (1 - v["rest"] * np.minimum(t / v["first"], 1)))}, **k)


def magnetised(path, v, h, outside=0.0, div=1e-16, **k):
    t = np.arange(0.0, 561.0, 1.5)
    shrink = (h / 0.375) ** v.get("order", 2.0)
    write(path, {
        "magnetic": dict(t=t, E_mag=1e-6 * (1 - v["loss"] * shrink * t / 507), divB_max=np.full_like(t, div * 3e-5 / h), B_max=np.full_like(t, 3e-5)),
        "fluid": dict(t=t, rest_mass=1.506 * (1 - v["mrest"] * t / 561), rho_c=1.28e-3 * (1 - v["rho"] * shrink * t / 561)),
    }, **k)
    planes(path, outside)


def planes(path, outside):
    """Two nested boxes of a plane y = 0 with a share `outside` of Σ b² |x| dA beyond 1.2 radii."""
    os.makedirs(path + "_fields", exist_ok=True)
    grids, far = [], lambda X, Z: np.hypot(X, Z) > 1.2 * J.RADIUS
    weigh = {}
    data = []
    for level, dx in ((1, 0.75), (2, 0.375)):
        x = -32 * dx + dx * np.arange(65)
        Z, X = np.meshgrid(x, x, indexing="ij")
        covered = (level == 1) & (np.abs(X) <= 12) & (np.abs(Z) <= 12)
        f = ~far(X, Z), far(X, Z)
        for k in (0, 1):
            weigh[k] = weigh.get(k, 0.0) + (np.where(covered, 0, f[k]) * np.abs(X) * dx**2).sum()
        data.append((level, dx, x[0], f))
    with h5py.File(path + "_fields/000000.h5", "w") as h:
        for level, dx, x0, (near, away) in data:
            b2 = near * (1 - outside) / weigh[0] + away * outside / weigh[1]
            h[f"level{level}_box0/b2"] = b2[:, None, :]
            grids.append(f'<Grid Name="level{level}_box0"><Topology Dimensions="65 1 65"/><Geometry><DataItem>{x0} 0.0 {x0}</DataItem>'
                         f'<DataItem>{dx} {dx} {dx}</DataItem></Geometry><Attribute Name="b2"><DataItem>{os.path.basename(path)}_fields/000000.h5:/level{level}_box0/b2</DataItem></Attribute></Grid>')
    open(path + "_fields.xmf", "w").write(f'<Xdmf><Domain><Grid><Grid><Time Value="561"/>{"".join(grids)}</Grid></Grid></Domain></Xdmf>')


def merger(path, v, grid, **k):
    """A wave whose strain peaks at the time asked for, its Ψ₄ the second derivative."""
    sys.path.insert(0, os.path.join(J.HERE, "..", "..", "neutron-star-merger", "tools"))
    import common as C
    t = np.arange(0.0, 2809.0, 6.0)
    R, rs = C.rstar(400.0)
    um = v["time"][J.MERGER.index(grid)] / MS
    fine = np.arange(-60.0, 2870.0, 0.5)
    u = fine - rs
    phi = 2 * math.pi * 1340 * C.TSUN * fine
    a = v["amp"] * C.MBIN / R * np.exp(-((u - um) / 300) ** 2)
    strain = a * np.exp(-1j * phi)
    p = np.interp(t, fine, np.gradient(np.gradient(strain, 0.5), 0.5).real) + 1j * np.interp(t, fine, np.gradient(np.gradient(strain, 0.5), 0.5).imag)
    tc = np.arange(0.0, 2809.0, 48.0)
    write(path, {
        "waves": dict(t=t, r400_l2m2_re=p.real, r400_l2m2_im=p.imag),
        "fluid": dict(t=t, rest_mass=J.ON_GRID[grid] * (1 - v["brest"] * t / 1600)),
        "constraints": dict(t=tc, H_rms=np.full_like(tc, v["H"])),
    }, **k)


def shocks(path, worse=1.0, shell=0.02, stopped=False):
    with open(path, "w") as f:
        for s, k in (("mc", 1.0), ("wenoz", worse)):
            for p in ("two_shocks", "two_rarefactions", "blast_1", "blast_2"):
                for n in (200, 400, 800):
                    f.write(f"SHOCK {p} {s} {n} stopped 0\nSHOCK {p} {s} {n} l1_rho {k * 20 / n}\n")
            f.write("".join(f"SHOCK blast_1 {s} 400 {q} {x}\n" for q, x in (("velocity_error", 1e-4), ("pressure_error", 5e-4), ("shell_error", shell), ("contact_zones", 7))))
            for p in ("balsara_1", "balsara_2", "balsara_3"):
                if stopped and s == "wenoz" and p == "balsara_3":
                    f.write(f"test x ... SHOCK {p} {s} 800 stopped 1\n")
                    continue
                f.write(f"test x ... SHOCK {p} {s} 800 stopped 0\n" + "".join(f"SHOCK {p} {s} 800 {q} {x}\n" for q, x in (("p_total_error", 0.01), ("velocity_error", 0.01), ("by_error", 0.01), ("density_error", 0.01), ("shell_peak", 0.6), ("divergence", 1e-15))))


def build(folder):
    for who, v in GOOD.items():
        for h in ("h025", "h0125"):
            collapse(f"{folder}/collapse_{h}_{who}", v)
        for g, h in J.MAGNETISED.items():
            magnetised(f"{folder}/magnetised_{g}_{who}", v, h)
        for g in J.MERGER:
            merger(f"{folder}/merger_{g}_{who}", v, g)
    collapse(f"{folder}/collapse_h025_kept_relative", GOOD["kept"])
    shocks(f"{folder}/shocks.txt")


K = GOOD["kept"]
FAULTS = {
    # name: (what is written over the good set, the test that must miss in the judge's order (shocks, collapse, field, merger), a part of a missed criterion's name)
    "a heavy horizon": (lambda f: collapse(f + "/collapse_h0125_kept", K | {"mass": 0.02}), 1, "horizon mass"),
    "no horizon": (lambda f: collapse(f + "/collapse_h0125_kept", K | {"first": 900.0}), 1, "rest mass until"),
    "a run that stops": (lambda f: collapse(f + "/collapse_h025_kept", K, result="non-finite state at t = 62"), 1, "reaches its end"),
    "a run without an output": (lambda f: (os.remove(f + "/merger_s48_kept.h5"), open(f + "/merger_s48_kept.log", "w").write("error")), 3, "reaches its end"),
    "rest mass lost (the star that lost 1.1 %)": (lambda f: magnetised(f + "/magnetised_h025_kept", K | {"mrest": 0.011}, 0.25), 2, "rest mass"),
    "a loss of field that does not converge": (lambda f: [magnetised(f"{f}/magnetised_{g}_kept", K | {"order": 0.3}, h) for g, h in J.MAGNETISED.items()], 2, "order of the loss"),
    "more field lost than with the defaults": (lambda f: [magnetised(f"{f}/magnetised_{g}_kept", K | {"loss": 0.25}, h) for g, h in J.MAGNETISED.items()], 2, "magnetic energy"),
    "a field at the edge": (lambda f: magnetised(f + "/magnetised_h025_kept", K, 0.25, outside=1e-3), 2, "outside"),
    "a divergence": (lambda f: magnetised(f + "/magnetised_h025_kept", K, 0.25, div=1e-9), 2, "divergence"),
    "a late merger": (lambda f: merger(f + "/merger_s64_kept", K | {"time": (8.20, 8.19)}, "s64"), 3, "merger time"),
    "a weak wave": (lambda f: merger(f + "/merger_s64_kept", K | {"amp": 0.20}, "s64"), 3, "amplitude"),
    "a larger constraint": (lambda f: merger(f + "/merger_s64_kept", K | {"H": 1.2e-4}, "s64"), 3, "Hamiltonian"),
    "shocks 20 % worse": (lambda f: shocks(f + "/shocks.txt", worse=1.2), 0, "L1 of the density"),
    "a shell 8 % off": (lambda f: shocks(f + "/shocks.txt", shell=0.08), 0, "shell_error"),
    "a strong shock that stops": (lambda f: shocks(f + "/shocks.txt", stopped=True), 0, "balsara_3"),
}


def main():
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR")) as top:
        good = top + "/good"
        os.makedirs(good)
        build(good)
        word, tests = J.judge(good, "kept", show=False)
        if word != "passed":
            [t.print() for t in tests]
        assert word == "passed", word
        o = merger_numbers(good)
        assert abs(o["time"] - 8.00) < 0.02 and abs(o["amplitude"] - 0.229) < 0.01, o
        assert abs(J.outside(good + "/magnetised_h025_kept_fields.xmf")) < 1e-15
        assert J.judge(good, "bare", show=False)[0] == "not run"
        print("the good set: passed; its form that was not run: not run")
        for n, (name, (change, which, part)) in enumerate(FAULTS.items()):
            folder = f"{top}/{n}"
            os.makedirs(folder)
            build(folder)
            change(folder)
            word, tests = J.judge(folder, "kept", show=False)
            words = [t.word() for t in tests]
            missed = [r[0] for t in tests for r in t.rows if r[3] is False]
            ok = word == "missed" and [i for i, w in enumerate(words) if w == "missed"] == [which] and any(part in m for m in missed) and "not run" not in words
            print(f"{'as it must' if ok else 'WRONG':12}{name}: {', '.join(missed)}")
            assert ok, (words, missed)
        # the defaults stop, the candidate does not: nothing is worse
        folder = top + "/last"
        os.makedirs(folder)
        build(folder)
        merger(folder + "/merger_s48_default", GOOD["default"], "s48", result="con2prim failed")
        assert J.judge(folder, "kept", show=False)[0] == "passed"
        print("the defaults stop and the candidate does not: passed")


def merger_numbers(folder):
    return J.merger(J.Run(folder, "merger_s64_kept"), "s64")


main()
