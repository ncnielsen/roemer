"""No mark: a pulse in the lapse satisfies the constraints and runs into the boundary. What violation does each condition make (largest norm
inside r <= 16, t <= 40), and how large is the disturbance of the lapse that comes back (largest |a| at r <= 2 for 24 <= t <= 40)?
Writes results/gauge_sphere.json."""
import json
import os
import numpy as np
import sphere as s

res = {}
for bc in ("today", "today-K", "B", "C1", "D"):
    rows = []
    for n in (101, 202, 404):
        m, cm, ln = s.build(n, 20.0, bc, "biased")
        u0 = np.zeros((8, n))
        u0[1] = np.exp(-ln.x**2 / 2)
        o, cm, ln = s.run(n, 20.0, bc, 40.0, "biased", u0.ravel(), every=4)
        back = max(np.abs(u.reshape(8, -1)[1][ln.x <= 2]).max() for t, _, u in o if t >= 24)
        rows.append((ln.h, max(e for _, e, _ in o), float(back)))
    res[bc] = rows
    print(bc, " ".join(f"h={h:.3f}: violation {e:.2e}, lapse back {b:.2e};" for h, e, b in rows), flush=True)
json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../results/gauge_sphere.json"), "w"), indent=1)
