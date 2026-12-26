# Getting the published comparisons to pass

**Where we are:** 14 comparisons with papers fail. They are not 14 separate faults. Six involve stars, and that is the real problem.

## What another code has already shown us
- We have built GR-Athena++, an established open code, and run some of our failing empty-space tests in it.
- In two of them it behaves as Roemer does: the expanding universe (Gowdy) ends at the same time, and the gauge wave is not damped. So those are not simply "others can, we can't".
- We have not yet done this for stars. That is the most important step in this plan.

## Group 1: empty space, waves and boson stars (8 failures)
- **Noise:** a real weakness. Most codes correct the drifting quantities at every step; we do it only as an option. With it the check passes.
- **Collapsing universe, three gauge waves, boson stars:** the evidence is that Roemer is right and the old check was a poor one. Blind runs are under way.
- **Waves far from the binary:** the fault is in the analysis, not the simulation. Decided by new runs with the method fixed beforehand.
- **Expanding universe:** a real miss. The option that helps also makes the error larger, so it stays failed until we find something better.

## Group 2: stars (6 failures)
Work from simple to hard, because each step builds on the one before.
1. **Star at rest.** Two causes known: the outer edge, and an error in how we reconstruct the gas. Repair both.
2. **Unstable star.** Stop the loss of thin matter, then run it again on a finer grid.
3. **Merger of two neutron stars.** Our times do not settle as the grid gets finer. Two runs are queued to separate the causes.
4. **Three magnetised mergers.** They probably inherit faults from 1 to 3, so they wait. They need rented cards.

## How we use other codes
- The papers are checked as well (D96): the paper's own code where it is public, and another code, on the paper's problem. That shows whether a miss is ours or the paper's.
- Each problem must show something the others cannot: another area of physics, other settings, a longer time, graphics card against processor (D94). Several spacings, or a second code, of one problem count as one comparison.
- Standing rule (D93): run the latest version of the other code on a problem, then Roemer on the same problem. Its version is recorded, both run at two spacings or more, and the criteria are set before the runs.
- Give both codes the same star, grid and settings, and find the first time and place where they differ. Start with the star at rest, which is cheap.
- Test one part at a time: gas on a fixed spacetime, then spacetime alone, then both together.
- When we find a difference, we write down in words what the other code does and why. The repair is then written from the equations and papers. No code is copied.
- Use a second code, the Einstein Toolkit, only where the first gives no clear answer.
- A full merger in another code is probably too heavy for our computers. There we compare with their published waveforms.

## Rules
- Criteria are set before each run, and never moved to make a check pass. A repair must not make another check clearly worse.
- No new physics until the star at rest and the unstable star are settled.
- The website says for each failure whether the cause is known, and what another code gives.

## Order and time
- First publish 0.15. Then this becomes the core of 0.16.
- Star at rest side by side with the other code: about 2 to 3 days. Unstable star: about 2 days more. The merger: 1 to 2 weeks, mostly computing. These are guesses.
- My guess for the result: 5 to 7 of the 8 in group 1 can be settled in 0.16, and 1 or 2 of the 6 with stars. The magnetised mergers come later.

## Decided by the Author, 24 December 2026
- "Yes to all": this plan; GR-Athena++ on iconia's processor, run as it is, nothing copied; a check that passes a blind run counts as passed, with the old failure described in the same row (D91, D92).
- D106, 25 December: the merger of two neutron stars (Group 2, step 3) and the magnetised mergers (step 4) are for 0.17. 0.16 is not held for them.
