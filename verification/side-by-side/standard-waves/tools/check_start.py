#!/usr/bin/env python3
"""The start of a noise run of the Toolkit (../PLAN.md, section 14): check_start.py start|read NAME RHO, in the folder of the runs. Ends with 1 if the start is not the one asked for.
start: NAME_start.log names every field and no warning about them, and all 13 fields carry noise. read: NAME_read has the same fields, and its Γ̂ fits its metric."""
import os, re, sys

FIELDS = [q + c for q in "gk" for c in ("xx", "xy", "xz", "yy", "yz", "zz")] + ["alp"]


def first(folder, name):
    """(smallest, largest) at the first output"""
    out = []
    for q in ("minimum", "maximum"):
        out.append(next(float(w[2]) for w in map(str.split, open(f"{folder}/{name}.{q}.asc")) if w and w[0][0] != "#"))
    return out


def size(folder, name):
    flat = 1.0 if name in ("gxx", "gyy", "gzz", "alp") else 0.0
    return max(abs(v - flat) for v in first(folder, name))


def faults(part, name, rho):
    bad, amp = [], 1e-10 / rho ** 2
    log = open(f"{name}_{part}.log", errors="replace").read()
    if part == "start":
        named = {w.split("::")[-1].lower() for w in re.findall(r"Adding initial data noise to (\S+)", log)}
        if missing := [f for f in FIELDS if f not in named]:
            bad.append("the log does not say that noise was added to " + " ".join(missing))
        bad += [l.strip() for l in log.splitlines() if "WARNING" in l and ("(Noise)" in l or "CCTK_TraverseString" in l)]
    sizes = {f: size(f"{name}_{part}", f) for f in FIELDS}
    print(f"{name} {part}: largest noise of each field, over {amp:g}: " + " ".join(f"{f} {s / amp:.3f}" for f, s in sizes.items()))
    if not all(0.35 * amp <= s <= 1.01 * amp for s in sizes.values()) or max(sizes.values()) > 1.3 * min(sizes.values()):
        bad.append("the noise has not the same size in all fields, or not between 0.35 and 1.01 of the number in the input")
    gamma = max(size(f"{name}_{part}", f"cXt{i}") for i in (1, 2, 3))
    print(f"{name} {part}: largest difference of the evolved and the metric's Γ̂: {gamma:.2e}" + (" (not used: written before the edge was filled)" if part == "start" else ""))
    if part == "read":
        if not gamma <= 1e-12:
            bad.append("Γ̂ does not fit the metric: the periodic edge was not filled before it was computed")
        for f, s in sizes.items():
            if abs(s - size(f"{name}_start", f)) > 1e-3 * amp:
                bad.append(f"{f} is not what the first input wrote")
    return bad


if __name__ == "__main__":
    bad = faults(sys.argv[1], sys.argv[2], int(sys.argv[3]))
    for b in bad:
        print("REFUSED:", b)
    sys.exit(bool(bad))
