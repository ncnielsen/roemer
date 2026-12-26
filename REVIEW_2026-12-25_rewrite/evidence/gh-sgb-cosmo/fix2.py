p='<SCRATCH>/reviews/gh-sgb-cosmo.md'
s=open(p).read()
def r(a,b,n=1):
    global s
    assert s.count(a)==n,(s.count(a),a[:90])
    s=s.replace(a,b)
import re
L=lambda f:[l for l in open('<SCRATCH>/areas/gh-sgb-cosmo/p4_band/'+f) if '|C| inner' in l]
def at(f,t):
    for l in L(f):
        m=re.search(r't +([\d.]+) +\|C\| inner (\S+).*max\|g-exact\| inner (\S+)',l)
        if abs(float(m[1])-t)<1e-6:
            q=lambda v:f"{float(v):.1e}".replace('e-0','e-')
            return q(m[2])+' / '+q(m[3])
c={('a = 0, h = 0.4, faces at 6.4M',15):at('m_0.0.log',15),('a=0',100):at('m_0.0.log',100),('a = 0.7',15):at('m_0.7.log',15),('a=.7',100):at('m_0.7.log',100),('g',50):at('h_minus.log',50)}
print(c)
r("| run | t | as shipped | H_a held in the band | band held (`boundary = \"fixed\"`) |\n|---|---|---|---|---|","| run | t | as shipped | H_a held in the band | band held (`boundary = \"fixed\"`) | repair 2 below |\n|---|---|---|---|---|---|")
r("| 15 | 2.3e-3 / 3.7e-2 | 3.6e-4 / 5.1e-4 | 3.6e-4 / 4.9e-4 |",f"| 15 | 2.3e-3 / 3.7e-2 | 3.6e-4 / 5.1e-4 | 3.6e-4 / 4.9e-4 | {c[('a = 0, h = 0.4, faces at 6.4M',15)]} |")
r("| 100 | **4.4e-2 / 0.70** | 3.9e-4 / 4.5e-3 | 3.6e-4 / 4.9e-4 |",f"| 100 | **4.4e-2 / 0.70** | 3.9e-4 / 4.5e-3 | 3.6e-4 / 4.9e-4 | {c[('a=0',100)]} |")
r("| 15 | 6.3e-3 / 7.3e-2 | 5.6e-3 / 6.4e-2 | 4.1e-4 / 7.3e-4 |",f"| 15 | 6.3e-3 / 7.3e-2 | 5.6e-3 / 6.4e-2 | 4.1e-4 / 7.3e-4 | {c[('a = 0.7',15)]} |")
r("| 100 | **5.9e-2 / 0.85** | 4.6e-2 / 0.70 | 4.1e-4 / 7.2e-4 |",f"| 100 | **5.9e-2 / 0.85** | 4.6e-2 / 0.70 | 4.1e-4 / 7.2e-4 | {c[('a=.7',100)]} |")
r("| 50 | **3.3e-3 / 0.15** | 2.2e-4 / 9.1e-4 | |",f"| 50 | **3.3e-3 / 0.15** | 2.2e-4 / 9.1e-4 | | {c[('g',50)]} |")
r("| 9.9e-5 / 2.8e-4 | |\n","| 9.9e-5 / 2.8e-4 | | |\n"); r("| 4.2e-4 / 6.0e-4 | |\n","| 4.2e-4 / 6.0e-4 | | |\n"); r("| 3.8e-4 / 3.5e-4 | |\n","| 3.8e-4 / 3.5e-4 | | |\n"); r("| 6.0e-4 / 6.8e-4 | |\n","| 6.0e-4 / 6.8e-4 | | |\n")
r("- Cause. The rule ∂_t u","""- What a user sees, in the geometry of the guide's example (41 points, 0.4M; one level): the irreducible mass of the horizon, exactly 1, reads 0.9995 at the start, 0.983 at 20M, 0.931 at 40M and **0.896 at 50M**, a hole that shrinks,
  which general relativity forbids; the constraint column grows 15 times. No message. With the repair below: 0.9990 at 50M (`h_as_is.log`, `h_minus.log`).
- Cause. The rule ∂_t u""")
r("""array (24 or 27 numbers per band point) and one subtraction per value; H_a then stays exactly, a Kerr hole at rest too, and waves still leave. Both writings, `grid.rs:552` and `gh.cu:326-348`.
     (Probe: see "Trial of the repair" below.)""","""array (24 or 27 numbers per band point) and one subtraction per value, about 1 % of the band's own work; H_a then stays exactly, a Kerr hole at rest to truncation error, and waves leave as before, since the rule on the departure is the same.
     Both writings, `grid.rs:552` and `gh.cu:326-348`; R(u₀) is computed on the processor from the run file's data, also on resuming, so both devices keep the same bits and the checkpoint does not change. u₀ is the hole alone, not a wave that the data contain;
     a moving hole needs ∂_t u₀ added. **Tried** (last column; `fast.rs`, `step_minus`): it cures both spins. A slow growth is left (metric 7e-3 to 8e-3 at 100M, |C| up by a fifth), which `"fixed"` does not have: so do step 1 as well.""")
r("""every sGB run file, where it is far weaker because the guide's example has its faces at 102M (the disturbance needs ~100M to arrive;
  the published comparison ran to about there).""","""every sGB run file, where the guide's example is hardly touched (its faces are at 102M and it ends at 100M), but a user's smaller box is.""")
r("checks only radius > 0 and 0 < buffer < 1; compare","checks only radius > 0 and 0 < buffer < 1 (it does refuse a buffer without `from_horizon`); compare")
r("""### GSC-11. Periodic test""","""### GSC-11. A moving hole: the excised sphere follows the initial data's straight line and not the hole, runs ahead of it and reaches the horizon's front
- Severity: **low** (the reader warns that moving holes are not supported). Evidence: RUN, `P/p6_parse/guide_moves.txt`: v = 0.3, h = 0.4M, 29 points, `follow = false`, `from_horizon = false`. It adds to BUG-3 (23 December: "only warns").
- Where: `W/gh/run.rs:292-342` (`Follow`), warning `W/gh/runfile.rs:125-135`. Also on `main`: yes.
- What happens: after 3M the horizon's centre has moved from 0.80 to 1.24 where the hole should be at 1.70, and the sphere (radius 1.5 about 1.70) touches the horizon's front at 3.2; the constraint has grown 55 times. The run goes on and stops at t = 3.1 with
  "no full point inward of [3.6, −0.4, 0.0]", which does not say that the sphere has reached the edge of the box. Expected: a stop as soon as the sphere is not inside the horizon found last. I did not separate the share of the outer boundary (GSC-1) from that of the copied rates.
- Proposed change: refuse `velocity ≠ 0` with an excision until there is a treatment, or at least stop on that condition. Effort S. No other run changes.

### GSC-12. Periodic test""")
r("### GSC-12. Two sentences of the guide","### GSC-13. Two sentences of the guide")
r("the constraint of one system cannot be taken on another's grid (GSC-12)","the constraint of one system cannot be taken on another's grid (GSC-13)")
r("## Checked and found right\n","""No open branch touches `gh/`, `sgb/`, `cosmology/` or their kernels (every remote branch compared with its merge base), so none of these is being treated.

## Checked and found right
""")
r("Speed: nothing measurable (the band costs 13 % of a step at 33³, GSC-6). Open branch: see the end of the list. Earlier ID: none.","Speed: see 2 (the whole band is 13 % of a right-hand side at 33³, GSC-6). Earlier ID: none.")
r("- Fine grids: all my hole evolutions have h = 0.3 or 0.4M on one box;","- Fine grids: all my hole evolutions have h = 0.3 or 0.4M on one box (the guide's example has three; the band acts on level 0 only);")
open(p,'w').write(s); print('ok')
