"""Curves of Fig. 7 of Babiuc et al. 2008 (arXiv:0709.3559), read from the vector files of the paper's source.
    python3 -I babiuc_fig7.py FOLDER_WITH_mex1resfig08.eps_AND_mex1resfig09.eps > babiuc_fig7.csv
The figure shows the largest error of g_xx times rho^2 (the scale puts the three curves on each other); here it is divided by rho^2 again."""
import re
import sys

X0, X1, Y0 = 0.1941, 1.1, 0.15          # the frame: t = 0 and 1000, error 0
UNIT = {"0.01": ("mex1resfig08", 0.85 - 0.15, 0.05), "0.1": ("mex1resfig09", 0.7333 - 0.15, 0.50)}   # height of the uppermost numbered tick above 0, and its value

print("amplitude,rho,t,linf_gxx")
for amplitude, (name, height, value) in UNIT.items():
    curves = []
    for line in open(f"{sys.argv[1]}/{name}.eps", errors="replace"):
        m = re.match(r"^([\d.-]+) ([\d.-]+) ([ml])$", line.strip())
        if m and m[3] == "m":
            curves.append([])
        if m:
            curves[-1].append((float(m[1]), float(m[2])))
    curves = [c for c in curves if len(c) == 101]       # one point every 10 crossing times
    assert len(curves) == 3                             # in the legend's order: rho = 1, 2, 4
    for rho, c in zip((1, 2, 4), curves):
        for x, y in c:
            t = 1000 * (x - X0) / (X1 - X0)
            print(f"{amplitude},{rho},{round(t, -1):.0f},{(y - Y0) / height * value / rho**2:.5e}")
