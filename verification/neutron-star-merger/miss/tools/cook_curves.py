"""The curves of Cook et al. 2023 (arXiv:2311.04989), Figs. 18 and 19, from the vector drawings in the paper's source.

usage: python3 cook_curves.py FOLDER_WITH_fig18.pdf_fig19.pdf OUT.json     (needs pdftocairo)
The scales come from the drawings' own major ticks. Times are the figure's t - r* in ms, amplitude R|h22|/M, frequency M omega22,
phase differences in rad against GR-Athena++ N = 64 (the figure shows their absolute value; N = 128 is multiplied by Q2 there)."""
import json, re, subprocess, sys, tempfile, os
import numpy as np

COL = {"12.156677%": "gra", "100%": "bam_wenoz", "17.254639%": "bam_efl"}


def paths(pdf):
    with tempfile.TemporaryDirectory() as d:
        out = os.path.join(d, "f.svg"); subprocess.run(["pdftocairo", "-svg", pdf, out], check=True); s = open(out).read()
    for m in re.finditer(r"<path ([^>]*)/>", s):
        a = m.group(1); d = re.search(r' d="([^"]*)"', a); st = re.search(r'stroke="rgb\(([^,]*),', a)
        if d and st and st.group(1) in COL:
            p = np.array([float(x) for x in re.findall(r"-?\d+\.?\d*", d.group(1))]).reshape(-1, 2)
            w = float(re.search(r'stroke-width="([^"]*)"', a).group(1)); da = re.search(r'dasharray="([^"]*)"', a)
            yield COL[st.group(1)], w, da.group(1) if da else None, p


def main(folder, out):
    T = lambda x: (x - 60.480469) / (103.679688 - 60.480469) * 2.5
    amp = lambda y: (y - 243.852) / (273.297 - 243.852) * 0.2
    om = lambda y: (y - 118.25) / (143.098 - 118.25) * 0.2
    dph = lambda y: 10 ** ((y - 81.117) / (81.117 - 54.961) * 2)
    r = {"merger_ms": {}, "re": {}, "amp": {}, "Momega": {}, "dphi": {}}
    for c, w, da, p in paths(f"{folder}/fig19.pdf"):
        y = p[0, 1]
        if len(p) == 2:
            if p[0, 0] == p[1, 0]:
                r["merger_ms"][{"3.7 1.6": "gra_n96", "1 1.65": "gra_n128"}.get(da, "gra_n64" if c == "gra" else c)] = T(p[0, 0])
            continue
        name = "gra_n64" if c == "gra" else c
        if y > 207: r["re" if w < 1 else "amp"][name] = [T(p[:, 0]).tolist(), amp(p[:, 1]).tolist()]
        elif y > 118: r["Momega"][name] = [T(p[:, 0]).tolist(), om(p[:, 1]).tolist()]
        else: r["dphi"][{"4.625 2": "gra_n96", "1.25 2.0625": "gra_n128_times_Q2"}.get(da, c)] = [T(p[:, 0]).tolist(), dph(p[:, 1]).tolist()]
    # Fig. 18: the main panel's curves are the ones that start at the right (j = 3.85) at y = 230.3; the inset is left out
    J = lambda x: 3.2 + (x - 50.398) / (352.801 - 50.398) * 0.7
    E = lambda y: -0.04 + (y - 234.205) / (234.205 - 202.856) * 0.01
    r["Eb"], r["j_merger"] = {}, {}
    for c, w, da, p in paths(f"{folder}/fig18.pdf"):
        name = "gra_n64" if c == "gra" else c
        if len(p) > 20 and p[0, 1] > 229: r["Eb"][name] = [J(p[:, 0]).tolist(), E(p[:, 1]).tolist()]
        if len(p) == 2 and p[0, 0] == p[1, 0] and p[:, 1].max() > 239: r["j_merger"][name] = J(p[0, 0])
    rd = lambda o: {k: rd(v) for k, v in o.items()} if isinstance(o, dict) else [rd(v) for v in o] if isinstance(o, list) else float(f"{o:.6g}")
    json.dump(rd(r), open(out, "w"), separators=(",", ":"))


if __name__ == "__main__": main(sys.argv[1], sys.argv[2])
