p='<SCRATCH>/reviews/gh-sgb-cosmo.md'
s=open(p).read()
def r(a,b,n=1):
    global s
    assert s.count(a)==n,(s.count(a),a[:90])
    s=s.replace(a,b)
r("""  Through `gh::run::run` itself I ran only 2M (29³: |C| 1.7e-4 → 8.5e-4, M_irr 0.9994, "completed").""","""  Through `gh::run::run` itself I ran only 2M (29³: |C| 1.7e-4 → 8.5e-4, M_irr 0.9994, "completed"); the lead has since repeated it with real run files (33 points, h = 0.4M, one level): M_irr 0.9994 → 0.9775 at 15M with the default,
  0.9993 with `boundary = "fixed"`.""")
r("""radius 1.7 at spin 0.9 (r₊ = 1.436), radius 0.1 below one spacing, buffer 0.99.""","""radius 1.7 at spin 0.9 (r₊ = 1.436), radius 0.1 below one spacing, buffer 0.99. The lead has repeated the first case with a real run file: `roemer check` accepts it, the run completes, mass 0.962.""")
r("""and one subtraction per value, about 1 % of the band's own work;""","""and one subtraction per value (I estimate 1 % of the band's own work; not timed);""")
r("""That is very probably the answer to the note in `release_gate_0.11.md` ("may be the same error; not checked").""","""That is very probably the answer to the note in `release_gate_0.11.md` ("may be the same error; not checked"). The 22 % itself belongs to 32³, which I have **not** repeated: my run there was stopped unfinished after 12 minutes of processor time.""")
r("""- sGB with the coupling on near a radiative boundary (my run has λ = 0).""","""- sGB with the coupling on near a radiative boundary (my run has λ = 0).
- The scalar-induced waves at 32³ with today's code (GSC-5): stopped unfinished to free the machine.
- The repair of GSC-1 with refined levels, on the card, and with a wave passing through the band.""")
open(p,'w').write(s); print('report ok', len(s.split()), 'words')
