p='<SCRATCH>/reviews/gh-sgb-cosmo.md'
s=open(p).read()
def r(a,b,n=1):
    global s
    assert s.count(a)==n,(s.count(a),a[:90])
    s=s.replace(a,b)
r("logs `b2_*`, `g_*`, `r_*`, `z_*`, `s_*`). One box,","logs `b2_*`, `g_*`, `r_*`, `z_*`, `s_*`, `m_*`, `h_*`). One box,")
r("The stepper is a rearranged copy of the crate's that gives the same bits (GSC-6).","The stepper is a rearranged copy of the crate's that gives the same bits (GSC-6); the sGB rows use the crate's own.\n  Through `gh::run::run` itself I ran only 2M (29³: |C| 1.7e-4 → 8.5e-4, M_irr 0.9994, \"completed\").")
r("which general relativity forbids; the constraint column grows 15 times. No message.","which general relativity forbids; the RMS of |C_a| grows 15 times. Nothing warns: the run layer looks for non-finite values only.")
r("`\"fixed\"` is exact for a hole at rest (last column: constant to 100M at both spins)","`\"fixed\"` is exact for a hole at rest (its column: constant to 100M at both spins)")
r("""with every key left at its default, at spin 0 and 0.7; pass mark as in `:460` (the constraint must not grow by more than 1.2).
  As shipped it fails by a factor of 100. Effort S. No result changes.""","""with every key at its default but gamma0 = 1 (the guide's example), at spin 0 and 0.7; pass mark as in `:460`: the constraint at 100M at most 1.2 times
  that at 5M. As shipped it is 51 times (spin 0, 33 points). Effort S. No result changes.""")
r("""It answers the note in `release_gate_0.11.md` ("may be the same error; not checked"): it was.""","""That is very probably the answer to the note in `release_gate_0.11.md` ("may be the same error; not checked").""")
open(p,'w').write(s); print('ok')
