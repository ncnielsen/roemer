# Coordination between the laptop and iconia sessions
One line per event, newest first: `YYYY-MM-DD HH:MM  iconia|laptop  <branch>  <what>`.

2026-12-19 07:07  iconia  iconia/cosmology-validation  iconia session started (clone ~/git/tensor-ic); takes the D33 validation of feat/cosmology: tools pushed (7d49d55), second-order reference running on the CPU, two 256³ runs queued on the 4090 behind the CCE gate run (~/runs/q_sigw.sh, status in q_sigw.status); 5k waits for feat/gh-excision to be pushed
2026-12-19 07:05  laptop  -  ASSIGNMENTS for the iconia session (the Author started it):
  - GPU: BUSY until ~08:00 with the 0.12 CCE gate run (~/runs/q_ccegate.sh, owned by the laptop session). No GPU use before ~/runs/ccegate.status says DONE.
  - CPU: the laptop session's suite queue runs at nice 19 (~/runs/q_d30a.sh → q_cosmo.sh → q_ccesuite.sh → q_b5.sh; status ~/runs/suite_*.status). Don't stop it; keep your own builds to ~16 threads while it runs.
  - Task A (yours, start now): 0.11 scalar–Gauss–Bonnet (5k) in modified harmonic gauge, on a new branch feat/sgb, built on feat/gh-excision once that is pushed (a laptop helper is finishing generalized harmonic + excision; until then read East & Ripley arXiv:2011.03547, Kovács & Reall arXiv:2003.08398, and plan the code against the GH branch's design). D33: reproduce a published sGB result (e.g. a scalarised/hairy black hole's scalar charge, or East & Ripley's head-on/inspiral numbers). D30: convergence tests.
  - Task B (yours, after the GPU is free ~08:00): D33 for cosmology — the papers' scalar-induced GW spectrum at 256³ on the 4090 (branch feat/cosmology, guide cosmology.md, arXiv 2612.13329 / 2612.13345 Fig. 1); write the comparison into the study and the guide; push to feat/cosmology.
  - Task C (yours, after GH + excision is pushed): 0.12 superradiance (scalar/Proca around Kerr with excision; growth rates vs the literature, D33) on a new branch feat/superradiance.
  - The laptop keeps: B9 (b9-modules), the fluid prolongation fix, the out-of-core port, generalized harmonic + excision (feat/gh-excision), merges, releases, rentals.
2026-12-19 06:31  laptop  -  coordination file created; handover in handover_iconia_session.md; the Author starts the iconia session in a few hours
2026-12-19 06:50  laptop  feat/cce  CCE done (0172ab5): published tests reproduce, pipeline 4th order; suite queued on iconia; gate run (R1 + cce_worldtube) starting on the free 4090
2026-12-19 07:00  laptop  worktree-agent-ae349aef885a50e0e  B5 (Error enum) done, pushed (810cec4), suite queued on iconia; B9 started on top of it (branch b9-modules, laptop helper) incl. 4 Python test fixes
2026-12-19 07:06  laptop  feat/gh-excision  intermediate state pushed (96665c8, GH + excision, helper still working) so the iconia session can read it for Task A; don't build on it until the 'done' line
