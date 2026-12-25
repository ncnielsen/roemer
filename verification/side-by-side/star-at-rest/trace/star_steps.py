#!/usr/bin/env python3
"""Where and when the two codes part (PLAN.md): python3 star_steps.py check|state|steps|runs PROGRAM OURS.all THEIRS.all WORK [key=value ...]
The keys go to the program's steps (gamma=2.00001). PROGRAM: the example star_side_by_side. WORK: a folder for its files."""
import os
import shutil
import subprocess
import sys

import numpy as np

H, M, GHOSTS, DT, BOX = 0.5, 24, 5, 0.125, 15
S6 = ("xx", "xy", "xz", "yy", "yz", "zz")
NAMES = ["chi", *("gt_" + c for c in S6), "K_hat", *("At_" + c for c in S6), "Theta", "Gamt_x", "Gamt_y", "Gamt_z", "alpha", "beta_x", "beta_y", "beta_z",
         "D", "S_x", "S_y", "S_z", "tau", "rho", "v_x", "v_y", "v_z", "p"]
Z, F = 22, 32
SIZE = np.array([1.0] * Z + [1.28e-3] * 5 + [1.28e-3, 1, 1, 1, 1.64e-4])
GROUPS = {"chi": [0], "gt": range(1, 7), "K_hat": [7], "At": range(8, 14), "Theta": [14], "Gamt": range(15, 18), "alpha": [18], "beta": range(19, 22), "D": [22], "S": range(23, 26), "tau": [26],
          "rho": [27], "v": range(28, 31), "p": [31]}
AXIS = (np.arange(M) + 0.5) * H
X = np.stack(np.meshgrid(AXIS, AXIS, AXIS, indexing="ij"))
R = np.sqrt((X**2).sum(0))
INBOX = (np.indices((M, M, M)) < BOX).all(0)
ZONES = {"inside": R < 7.125, "surface": (R >= 7.125) & (R <= 9.125), "outside": R > 9.125}


def states(path):
    """t[k], state[k][field, x, y, z]"""
    v = np.fromfile(path, "<f8").reshape(-1, 1 + F * M**3)
    if not np.isfinite(v).all():
        sys.exit(f"{path}: values that are not finite")
    return v[:, 0], np.moveaxis(v[:, 1:].reshape(-1, M, M, M, F), -1, 1)


def parity():
    s = np.ones((F, 3))
    for b in (1, 8):
        for i, c in enumerate(S6):
            for a, x in enumerate("xyz"):
                s[b + i, a] = (-1) ** c.count(x)
    for b in (15, 19, 23, 28):
        s[b:b + 3] = 1 - 2 * np.eye(3)
    return s


def checkpoint(path, s):
    """The state s[field, x, y, z] as the file from which the example goes on, at step 0."""
    n, par = M + GHOSTS, parity()
    full = np.zeros((F, n, n, n))
    full[:, GHOSTS:, GHOSTS:, GHOSTS:] = s
    for a in range(3):
        v = np.moveaxis(full, a + 1, 1)
        v[:, :GHOSTS] = par[:, a, None, None, None] * v[:, GHOSTS:2 * GHOSTS][:, ::-1]
    p = np.moveaxis(full, 0, -1).reshape(-1, F)
    np.concatenate([[0.0], p[:, :Z].ravel(), p[:, Z:Z + 5].ravel(), p[:, Z + 5:].ravel()]).astype("<f8").tofile(path)


def step(program, work, s, *words):
    """Roemer's state after one step from s"""
    shutil.rmtree(work, ignore_errors=True)
    os.makedirs(work)
    checkpoint(f"{work}/a.ck", s)
    for e in ("txt", "snap"):
        open(f"{work}/a.{e}", "w").close()
    done = subprocess.run([program, f"{work}/a", "h=0.5", "half=12", f"t={DT}", "fine=0", "until=1", "all=1", *words], capture_output=True, text=True, env={**os.environ, "RAYON_NUM_THREADS": "2"})
    if done.returncode or "resumed at step 0" not in done.stdout:
        sys.exit(f"the step failed: {done.stdout}{done.stderr}")
    t, v = states(f"{work}/a.all")
    if abs(t[-1] - DT) > 1e-12 or not (len(t) == 1 or np.array_equal(v[0], s)):
        sys.exit(f"not one step from the given state: times {t}")
    shutil.rmtree(work)
    return v[-1]


def matrix(s, b):
    return np.moveaxis(np.array([[s[b + S6.index("".join(sorted(i + j)))] for j in "xyz"] for i in "xyz"]), (0, 1), (-2, -1))


def projected(s):
    """det gt = 1 and tr At = 0"""
    s, g, a = s.copy(), matrix(s, 1), matrix(s, 8)
    g = g / np.cbrt(np.linalg.det(g))[..., None, None]
    a = a - g * np.einsum("...ij,...ij", np.linalg.inv(g), a)[..., None, None] / 3
    for c, n in enumerate(S6):
        i, j = "xyz".index(n[0]), "xyz".index(n[1])
        s[1 + c], s[8 + c] = g[..., i, j], a[..., i, j]
    return s


def largest(e, where):
    """group: (largest over the zone in units of the size, field, r, point)"""
    out = {}
    for name, rows in GROUPS.items():
        v = np.abs(e[list(rows)]) / SIZE[list(rows)][:, None, None, None] * where
        k = np.unravel_index(v.argmax(), v.shape)
        out[name] = (float(v[k]), NAMES[list(rows)[k[0]]], float(R[k[1:]]), tuple(float(AXIS[i]) for i in k[1:]))
    return out


def rms(e, rows, where):
    return float(np.sqrt((e[list(rows)][:, where] ** 2).mean()))


def check(program, ours, theirs, work):
    _, a = states(ours)
    _, b = states(theirs)
    ok = []

    def say(name, good, text):
        ok.append(good)
        print(f"{'passed' if good else 'FAILED'}  {name}: {text}", flush=True)

    n = [int((step(program, work, a[k]) != a[k + 1]).sum()) for k in range(4)]
    say("1 the way through the checkpoint is exact", not any(n), f"values that differ after steps 1 to 4: {n}")
    here = step(program, work, b[1])
    e = step(program, work, b[1], "bc=none") - here
    say("2 the box is free of the edge", not e[:, INBOX].any() and e.any(), f"{(e[:, INBOX] != 0).sum()} values differ in the box, {(e != 0).sum()} beyond; nearest at a largest coordinate of {X.max(0)[(e != 0).any(0)].min():g}")
    if not all(ok):
        sys.exit("nothing further")
    top = lambda e, where: {k: v[0] for k, v in largest(e, where).items()}
    all_ = np.ones_like(INBOX)
    v = top(step(program, work, b[1], "ko=0.11") - here, all_)
    say("3 dissipation 0.11", max(v[k] for k in ("chi", "K_hat", "At", "alpha")) > 1e-13 and v["D"] <= 1e-13, ", ".join(f"{k} {x:.1e}" for k, x in v.items()))
    v = top(step(program, work, b[1], "riemann=hllc") - here, all_)
    say("3 HLLC", max(v[k] for k in ("D", "S", "tau")) > 1e-13, ", ".join(f"{k} {v[k]:.1e}" for k in ("D", "S", "tau")))
    e = step(program, work, b[1], "atm=1.1e-10") - here
    v, w = top(e, R >= 7.125), top(e, R < 3)
    say("3 atmosphere 1.1e-10", max(v[k] for k in ("D", "S", "tau")) > 1e-13 >= max(w[k] for k in ("D", "S", "tau")), f"from r = 7.125 on D {v['D']:.1e}, S {v['S']:.1e}, tau {v['tau']:.1e}; r < 3 at most {max(w[k] for k in ('D', 'S', 'tau')):.1e}")
    print("all passed" if all(ok) else "NOT all passed")


def state(program, ours, theirs, work):
    """What the law of the gas is, from the numbers alone"""
    for name, path in (("ours", ours), ("theirs", theirs)):
        t, v = states(path)
        for k in (0, len(t) - 1):
            q = v[k]
            g = matrix(q, 1) / q[0][..., None, None]
            sg, u = np.sqrt(np.linalg.det(g)), np.moveaxis(q[28:31], 0, -1)
            e = (q[26] / sg + q[22] / sg + q[31]) * (1 - np.einsum("...i,...ij,...j", u, g, u)) - q[27] - q[31]                  # rho eps
            print(f"{name}, t = {t[k]:g}")
            for zone, w in (("r < 6", R < 6), ("r > 6, rho > 1e-7", (R >= 6) & (q[27] > 1e-7)), ("the thin gas around", q[27] < 1.5e-10)):
                a, b = 1 + q[31][w] / e[w], q[31][w] / (100 * q[27][w] ** 2)
                print(f"  {zone:20} 1 + p/(rho eps): {a.min():.9f} to {a.max():.9f}    p/(K rho^2): {b.min():.8f} to {b.max():.8f}")


def steps(program, ours, theirs, work, *words):
    _, b = states(theirs)
    for k in range(4):
        r, t = step(program, work, b[k], *words), b[k + 1]
        raw, e = t - r, projected(t) - projected(r)
        own = projected(r) - projected(b[k])
        print(f"\nSTEP {k + 1}: the other code's state after it, less Roemer's step from the same state (both with det gt = 1, tr At = 0)")
        for place, sel in (("in the edge-free box", INBOX), ("beyond it", ~INBOX)):
            for zone, z in ZONES.items():
                w = z & sel
                if not w.any():
                    continue
                print(f"  {zone}, {place} ({w.sum()} points)")
                big, change, first = largest(e, w), largest(own, w), largest(raw, w)
                for g, (v, f, rad, at) in sorted(big.items(), key=lambda q: -q[1][0] / max(change[q[0]][0], 1e-300)):
                    if v <= 1e-13 and first[g][0] <= 1e-13:
                        continue
                    left = f"; imposing leaves {rms(e, GROUPS[g], w) / max(rms(raw, GROUPS[g], w), 1e-300):.1%} of {first[g][0]:.1e}" if g in ("gt", "At") else ""
                    print(f"    {g:6} {v:.1e}  share {v / max(change[g][0], 1e-300):8.1e}  {f} at r = {rad:.2f} {at}{'  (rounding)' if v <= 1e-13 else ''}{left}")
                same = [g for g in big if big[g][0] <= 1e-13 and first[g][0] <= 1e-13]
                print(f"    the same to rounding: {', '.join(same) or 'none'}")
        print("  layers in the box, largest: " + "  ".join(f"{g:>8}" for g in GROUPS))
        for lo in range(0, 13):
            w = INBOX & (R >= lo) & (R < lo + 1)
            if w.any():
                big = largest(e, w)
                print(f"    r = {lo:2} to {lo + 1:2} ({w.sum():4})        " + "  ".join(f"{big[g][0]:8.1e}" for g in GROUPS))


def runs(program, ours, theirs, work):
    t, a = states(ours)
    _, b = states(theirs)
    d = np.array([projected(x) - projected(y) for x, y in zip(a, b)])
    start = {z: largest(d[0], w) for z, w in ZONES.items()}
    print("The starts, ours - theirs, largest in units of the size")
    for z, v in start.items():
        print(f"  {z:8}" + "  ".join(f"{g} {x[0]:.1e}" for g, x in v.items()))
    print("\nThe runs, less the difference of the starts: largest in each layer")
    for k in range(1, len(t)):
        print(f"  t = {t[k]:g}                    " + "  ".join(f"{g:>8}" for g in GROUPS))
        for lo in range(0, 21, 1):
            w = (R >= lo) & (R < lo + 1)
            if w.any():
                big = largest(d[k] - d[0], w)
                print(f"    r = {lo:2} to {lo + 1:2} ({w.sum():4})     " + "  ".join(f"{big[g][0]:8.1e}" for g in GROUPS))


if __name__ == "__main__":
    {"check": check, "state": state, "steps": steps, "runs": runs}[sys.argv[1]](*sys.argv[2:])
