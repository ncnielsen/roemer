# When codes do a thing differently: how the better method is chosen

Decided by the Author on 25 December 2026 (D103). It applies whenever a comparison with another code finds that a *different method*, not a fault, makes the difference. Each method gets a score out of 100. The highest score is proposed. **The Author always decides.**

| Part | Points | How they are given |
|---|---|---|
| **Numbers** | 50 | Tests with a known answer, or else the answer that finer and finer grids tend to. Equal shares per test, equal shares per case within a test. Within 5 % is a tie: half each. Otherwise the better takes the case |
| **Theory** | 25 | 25 to a method that raises the order of the whole scheme, or keeps a law exactly that the other breaks; 15 to 10 if it improves only one part; 12.5 each if theory does not tell |
| **Votes** | 25 | Codes ranked *for the problem in question*: 5 votes for the first, then 4, 3, 2, 1, and 1 for every later one. Shared in proportion to the votes. A code whose paper does not say what it does has no vote. Codes with a common source for that part count once |

1. **The ranking comes first,** from published results on that problem and from our own runs of the codes, never from who agrees with us. Roemer is ranked like the others.
2. **Tests, cases and shares are written down and committed before the runs.** What was already seen is said.
3. **A win through the votes alone is undecided.** If the loser has more points from numbers and theory together, or within 5 points of the winner's, no change is proposed; what would settle it is said.
4. What the score leaves out is told beside it: cost, where it runs (processor, cards, several cards), new failures.
5. How another code does it is taken from its papers or read off its numbers. The rules on tracing and on reading other codes (D101) are unchanged: nothing is copied.
6. Nothing changes without the Author's yes, and every change is marked in the changelog.
7. **An improvement is not an option** (the Author, 25 December). While it is tested, a method is a *candidate improvement*, with a switch that serves the comparison only. It is called an *improvement* once it is clearly better where it matters and the Author has seen and accepted every drawback that is left. Then it is simply how Roemer works: the old way and the switch go away. A setting stays only where users have a real choice to make, as each way is the better one for some problems.

## First use: gravity at the faces of the cells, for a star at rest (25 December 2026)
Weights and shares were chosen **after** the numbers had been seen, so this first use is not blind. Sources of the numbers: `verification/side-by-side/star-at-rest/balance` on `feat/star-balance-0.16`.

**Votes.** GR-Athena++ 5 (four cells, read off its numbers), IllinoisGRMHD 4 (4th order by default, arXiv:1501.07276, Sec. 3.1), BAM 3 (4th order by default, simple means as an option, arXiv:1104.4751, Sec. IV), AsterX 2 (4th order, arXiv:2406.11669, Sec. 3.2), GRaM-X 1 (linear, arXiv:2210.17509), Roemer 1 (mean of two). GRHydro, Spritz, WhiskyTHC, AthenaK: not found stated in their papers. The order of the ranking is partly judgement, as the papers' grids differ.

| | MC: two | four | WENO-Z: two | four |
|---|---|---|---|---|
| force left on the exact star (12.5) | 6.25 | 6.25 | 0 | 12.5 |
| speed of the gas, t = 25 to 50 (12.5) | 6.25 | 6.25 | 3.1 | 9.4 |
| density at the centre, same times (12.5) | 6.25 | 6.25 | 6.25 | 6.25 |
| a shock in a curved metric (12.5) | 8.3 | 4.2 | 8.3 | 4.2 |
| theory (25) | 10 | 15 | 10 | 15 |
| votes (25) | 3.1 | 21.9 | 3.1 | 21.9 |
| **sum** | **40.2** | **59.8** | **30.8** | **69.2** |

With MC the win comes from the votes alone (numbers and theory: 37.1 to 37.9), so it is undecided by rule 3. With WENO-Z it does not. **Decided (D104): two cells stay the default for now; WENO-Z with four cells is tested for long against today's default.**

## The long test (D104), written before any of its runs
**Question.** Does a star at rest keep better with WENO-Z and four cells than with MC and two, Roemer's default?

**Runs.** The star of `verification/side-by-side/star-at-rest/PLAN.md`: K = 100, Γ = 2, ρ_c = 1.28·10⁻³, HLLE, half-width 24, one octant, spacetime **evolving**. Spacing 0.5 to t = 1000 and 0.375 to t = 500. Two candidates: *today* (MC, two) and *new* (WENO-Z, four). At 0.5 also MC with four and WENO-Z with two, reported and not scored, to tell which part helps. The same at 0.5 with a fixed spacetime, reported only.

**Numbers (50),** the truth being that nothing changes. Five tests of 10 points; the two spacings are the cases of 1 to 4:
1. largest |ρ(t)/ρ(0) − 1| at the centre over the whole run;
2. its mean over t = 900 ± 100 (0.5), 400 ± 100 (0.375);
3. root mean square speed inside r = 6.5, mean over the same times;
4. |change of the rest mass| at the end;
5. a shock in a curved metric, to be run with *new* and *today* side by side: 200, 400 and 800 cells, errors of ρ, v and p, nine cases.

**Theory (25):** 15 to *new*, 10 to *today*: neither raises the order of the whole scheme at the star's surface, but MC is only first order where the density is largest, and WENO-Z is not. **Votes (25):** on the reconstruction, from the ranking above, counted before the runs end; the reconstruction each code's paper uses for its star.

**Besides the score,** *new* is not proposed if it crashes, or if it loses more than 10⁻³ of the rest mass by the end. (Seen before: 6·10⁻⁴ by t = 50 at 0.5, against 10⁻⁴ with MC, on a smaller box. So this may well fail; then the loss is what to mend first.) 10⁻³ is what WhiskyTHC reports for this star in a fixed spacetime (arXiv:1312.5004, Sec. 4.1).

**Known already:** the short runs to t = 50 with a half-width of 12, where the edge spoils the evolving case; the forces; the shock with each reconstruction, four against two and all other pairs in the same table. **Prediction:** *new* wins tests 1 to 3 at both spacings and 5, loses 4, and the limit on the mass is missed.

**Stopping.** Each run once. A change of ρ at the centre of more than 30 % ends a run. No setting is changed after the first run.
