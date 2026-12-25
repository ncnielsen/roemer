# Plan: verification to 100 % (decision D53, the Author, 22 December 2026)

Goal: every check on the website's Independent Verification pages decided, with a known cause for any failure, and every
"passed" judged against a pass mark fixed before its run. A failure is fixed in the code, never by changing a mark after
the result is known (D33, D42; changed criteria stay on record). 100 % passed may not be reachable for every check
(limits of a method or of our hardware); then the check stays failed with its cause stated.

Replacement checks (D81, 24 December 2026): where the check itself was flawed, a replacement counts as passed only if its mark was committed
before its run; the old failure is described in the same row, with the reason (D92, 24 December 2026). A result that needs a setting which is off by default is labelled "passed with this
option". A second judgement made with the numbers already known does not count.
Every such case needs a new run, made after the mark is committed and with the code that is to be judged; until it is judged the check stays failed.

New runs this asks for with 0.15's code (marks to be committed first): noise on flat space with the algebraic constraints imposed; Gowdy, collapsing and
expanding; the gauge wave in the puncture gauge (A = 0.07); the waves at infinity (the binary at M/48 with spheres at 30 to 70 M); the star at rest.

Status on 23 Dec 2026 (for 0.14.0): 65 checks, 47 passed, 16 failed, 2 not tested. The number of failures rose because checks
without a mark fixed beforehand were judged again with one. The table below is the plan of 22 Dec 2026 (0.12.0 released: 64 checks,
56 passed, 6 failed, 2 not tested); the present verdict of each check is on the website's Verification pages.

## The open checks

| Check | Now | What decides it | Cost | Version |
|---|---|---|---|---|
| Gravitational-wave memory (Mitman et al. 2021) | failed in 0.12 | passed at r = 30 in its second judgement (plan_memory.md); counts when 0.13 is published | none | 0.13 |
| Superradiance (Dolan 2018) | failed | cause found (finest box cutting the ergoregion), layout rule merged; validation run on our card, marks unchanged | free, about 9 h of card | 0.13 if it passes |
| Magnetised merger G2, merger time (Wen et al. 2026) | failed | B2 done 22 Dec (295 m): 18.03 ms (inside the mark) after 6.65 orbits (mark < 6.5): fails narrowly; the coarse grid explains most of the lateness. Next: a run at 221 m, near the paper's lower resolution | several GPUs | after 1.0 |
| Magnetised merger, finer grid (stage A/B) | done | see G2: results/g2_stageB | $22.74 | done |
| Magnetised merger G4, field growth | failed | cause unknown; amplification needs fine grids (the paper's 177 m?). A plan of its own first (D42: question, stopping rules, cheapest physics) | likely large; several GPUs | after 1.0 |
| A single magnetised star at rest | failed | the field's loss does not shrink with resolution as required (order 0.22 against 1.5): a diagnosis like CCE's and memory's | agent time, 1–2 days | 0.14 |
| Moving excision | failed | the research project (comoving spherical shells), D44 order | days | after multi-GPU |
| Two boson stars head-on (Helfer et al. 2021) | not tested | half-resolution step done 22 Dec (horizon found, E_rad not measured). CORRECTION 22 Dec: the paper's resolution needs about 150 GB once the boxes merge into cubes (64 GB counted only the separate boxes), so no 80 GB rental can do it: domain decomposition over several GPUs, or cuboid merged boxes | after 1.0 | after 1.0 |

## Making "passed" mean passed: the soft checks

Eight checks count as passed but were judged without a pass mark fixed beforehand ("Tested, no mark") or are plausibility
checks: among them the R1 binary against SXS and Brügmann et al. 2008, the binary neutron-star merger (Cook/Bernuzzi),
the unstable star (collapse/migration), the head-on collision (Anninos et al. 1995), the shock tube's coarse shell velocity,
the star in equilibrium. For each: a pass mark from the paper's own text committed before a new judgement; the judgement
on existing data where it suffices, else a cheap rerun (the R1 binary and the head-on are cheap; the neutron-star merger is
not). A plausibility check that cannot become a test with a mark (e.g. a published run that starts differently) is
replaced by a comparison that can, or stays labelled as plausibility and does not count as passed. Version: 0.14.

## Order
1. 0.13: memory, superradiance (if it passes) → about 58 of 64 (B2 did not settle G2).
2. 0.14: the magnetised star's diagnosis; the eight soft checks re-judged with marks fixed beforehand.
3. After 1.0 (several GPUs): G4 at fine resolution, the boson-star collision at the paper's resolution on our own cards;
   then moving excision.
Several papers per area of physics (D47) comes after this plan.
