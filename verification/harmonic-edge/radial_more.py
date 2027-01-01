"""Not in the plan, made after radial.py had missed R1: finite differences as a second method, other strengths of the extra term, other distances.

    python3 radial_more.py RADIAL_MODEL_FOLDER
"""
from radial import *  # noqa: F401,F403


def line(text, c):
    a = leading(c)["modes"][0]
    print(f"{text}: {a['rate']:+.3e} {a['freq']:+.3e}i, kappa {a['kappa']:.1e}", flush=True)


for g in (0.1, 0.3, 0.5, 2.0, 4.0):
    DAMPING[f"{g}"] = (lambda r, g=g: g + 0 * r, lambda r: 1 + 0 * r, 0.0)
print("Leading mode, K_a = D C_a + (1/r + c gamma0) C_a")
for c_ in (0.0, 0.5):
    for R in (32.0, 48.0):
        line(f"fourth-order differences, 200 points, c {c_}, gamma0 1, R {R}", Edge(Points(200, 1.5, R), "D1", lambda g0: c_ * g0))
for c_ in (0.01, 0.03, 0.1, 0.25, 1.0, 2.0):
    line(f"c {c_}, gamma0 1, R 32", Edge(Cheb(64, 1.5, 32.0), "D1", lambda g0: c_ * g0))
for R in (16.0, 22.0, 64.0, 96.0):
    line(f"c 0.5, gamma0 1, R {R}", Edge(Cheb(72, 1.5, R), "D1", lambda g0: 0.5 * g0))
for g in (0.1, 0.3, 4.0):
    line(f"c 0.5, gamma0 {g}, R 32", Edge(Cheb(64, 1.5, 32.0), f"{g}", lambda g0: 0.5 * g0))
