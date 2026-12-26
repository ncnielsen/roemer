"""Memory of a star run on one card by the project's own formula (solver/src/run/residency.rs), and what is left when buffers are kept only as
long as somebody reads them. Checked against `roemer check`: 41.03 GB and 57.64 GB of buffers for bns_g2_45km_n96s.toml at the start and merged.
usage: memory.py"""
NZ, NT = 22, 11                       # evolved fields of the spacetime; stress-energy fields that ride behind them in every copy
G = 8 / 1e9                           # doubles to GB
def cells(n): return (n - 1)**3
def band(n): return 12 * n * n         # parent points that a child's edge reads: 6 faces, 8 coarse layers (3 fine points or 4 fine cells, and a stencil of 6), (n/2)^2 points each
def faces(n): return 6 * ((n - 1) // 2)**2            # coarse faces of the interface
def total(lay, stress_in_copies=True, pooled=False, patches=False, face_registers=False, in_place=False, metric_once=False, slabs=1):
    """lay: (points a side, parent's points a side or None, has children, how many boxes) per level"""
    nz = NZ + (NT if stress_in_copies else 0)
    big = max(l[0] for l in lay); P, C = big**3, cells(big)
    shared = (34 * C + 46 * P + (53 * C if metric_once else 0)) / slabs + 16 * (big - 1)**2 + 16 * (big - 1) + C / 2 + (0 if stress_in_copies else NT * P)
    scratch = lambda n: (2 if in_place else 3) * nz * n**3 + (5 if in_place else 10) * cells(n)
    out = shared + (scratch(big) if pooled else 0)
    for n, q, kids, m in lay:
        p, c = n**3, cells(n)
        out += m * (nz * p + 10 * c + p + c + ((3 * n * 4 + 12 * n * 8) / 8 if q else 0))                  # state, primitives, weights, masks, stencils
        if q and not patches: out += m * nz * q**3                                                          # the parent's older state, a whole copy per child
        reg = lambda whole, at: 15 * (at if face_registers else whole)
        w = 0 if metric_once else 53 * c                                                                    # the cells' metric, kept from the end of the step until the children are done
        if kids: w += (2 * NZ * 2 * band(n) + 2 * 10 * band(n)) if patches else 2 * nz * p + 10 * c         # the states before and after its step
        if kids: w += reg(c, faces(n))
        if q: w += reg(c, faces(n))
        out += w * (1 if pooled else m)
        if not pooled: out += m * scratch(n)
    return out * G
start = [(133, None, 1, 1)] + [(133, 133, 1, 1)] * 4 + [(121, 133, 1, 1), (85, 121, 0, 2)]
merged = start[:-1] + [(205, 121, 0, 1)]
steps = [('as it is', {}), ('stress-energy once, not in every copy', dict(stress_in_copies=False)), ('and one set of work arrays for all boxes', dict(stress_in_copies=False, pooled=True)),
         ("and of the parent only what the child's edge reads", dict(stress_in_copies=False, pooled=True, patches=True)),
         ('and flux registers at the interface only', dict(stress_in_copies=False, pooled=True, patches=True, face_registers=True)),
         ('and the Runge-Kutta sum in place', dict(stress_in_copies=False, pooled=True, patches=True, face_registers=True, in_place=True)),
         ("and the cells' metric computed again, not kept", dict(stress_in_copies=False, pooled=True, patches=True, face_registers=True, in_place=True, metric_once=True)),
         ('and the cell work in four slabs of a box', dict(stress_in_copies=False, pooled=True, patches=True, face_registers=True, in_place=True, metric_once=True, slabs=4))]
print(f"{'':52} {'start':>8} {'merged':>8}   (GB of buffers, bns_g2_45km_n96s: {sum(l[0]**3 * l[3] for l in start) / 1e6:.1f} and {sum(l[0]**3 * l[3] for l in merged) / 1e6:.1f} million points)")
for name, k in steps: print(f'{name:52} {total(start, **k):8.2f} {total(merged, **k):8.2f}')
state = lambda lay: sum(m * (22 * n**3 + 10 * cells(n)) for n, q, k, m in lay) * G
print(f"{'the state alone (22 fields, 5 conserved, 5 primitives)':52} {state(start):8.2f} {state(merged):8.2f}")
