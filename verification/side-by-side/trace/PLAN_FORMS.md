# A setting with several forms: time integration

25 December 2026. "Order 3" is not one method. The second hidden trial was missed for that reason, or so we think ([RESULTS_PARTS.md](RESULTS_PARTS.md)). Part 0 looks whether it is the reason; parts 1 and 2, below, are the new rule and its proof.

## 0. After the seal: which method was it?

**This is looking after the answer was known. It repairs nothing: the second hidden trial stays missed.** Written before the look.

Roemer's step with three textbook methods of order 3 with three stages, in the place of the tool's (Kutta's), against the opened hidden run. Same measure as the tool: what is left of the difference, the mean over fields and times and the largest.
**It is the reason if** exactly one of them leaves at most 5 % in the mean and 10 % at most. If none does, the reason is another one.

| Method | nodes | rows | weights | Source |
|---|---|---|---|---|
| Kutta (the tool's) | 0, 1/2, 1 | 1/2; −1, 2 | 1/6, 2/3, 1/6 | table [1]; W. Kutta, Z. Math. Phys. 46, 435 (1901) |
| Heun | 0, 1/3, 2/3 | 1/3; 0, 2/3 | 1/4, 0, 3/4 | table [1] |
| Ralston | 0, 1/2, 3/4 | 1/2; 0, 3/4 | 2/9, 1/3, 4/9 | table [1], after A. Ralston, Math. Comput. 16, 431 (1962) |
| Shu and Osher | 0, 1, 1/2 | 1; 1/4, 1/4 | 1/6, 1/6, 2/3 | Gottlieb, Shu and Tadmor, SIAM Review 43, 89 (2001), eq. 4.2; as a table, arXiv:1809.04807, eq. 22; from C.-W. Shu and S. Osher, J. Comput. Phys. 77, 439 (1988) |

[1] "List of Runge–Kutta methods", Wikipedia, read on 25 December 2026. No program of others was read.
Every table is checked against the four conditions for order 3 (arXiv:1809.04807, eqs. 29 and 30).

---

# The new version of the tool: criteria

25 December 2026. Written before the proof, and frozen with the tool in one commit. The rule is in [RULE.md](RULE.md), "Time integration has several forms".

**In short, for the Author.** The tool may now say which method in time a run used, or that it was one we do not have in the list. Before anyone hides a third setting in the other code, it must find 49 of our own, sealed ones.

**Changed**
- Time integration of order 3 has five listed forms and order 2 three; "another form" is an answer.
- Pairs and unlisted methods are looked for only when no single part passes. That saves time and changes no answer.
- Hints are tried for the three best kinds by a straight line; a hint of a method in time does not name its form.
- Beside another setting only the order of a method in time is claimed, never its form.
- The limits for naming are the same: 5 % in the mean, 10 % at most, three times better than the next kind.
- A mixture with a weight above 15 is refused: it stands in for something else. Of 20 000 drawn methods of order 3 none needs more than 12.4.

Two more tables, checked like the others:

| Method | rows | weights | Source |
|---|---|---|---|
| SSP(4,3) | 1/2; 1/2, 1/2; 1/6, 1/6, 1/6 | 1/6, 1/6, 1/6, 1/2 | arXiv:1809.04807, eq. 23 |
| order 2: midpoint, Heun, Ralston | 1/2; 1; 2/3 | 0, 1; 1/2, 1/2; 1/4, 3/4 | table [1] |

## 1. Our own plants

As in [PLAN_PARTS.md](PLAN_PARTS.md), part 1: Roemer made different, sealed draws of the operating system, opened when all answers are written, run once with `try_parts.py`. 49 cases.

| Planted | Cases | Met if |
|---|---|---|
| nothing | 4 | "nothing" |
| one setting | 8, each once | that one, x within 5 %, no hint |
| a listed method in time | 8, each once | that order, and its form is the one named or among those not told apart; no hint |
| an unlisted method in time | 4 of order 3 and three stages, drawn; 1 of order 2 and two stages, drawn; 1 of order 2 and three stages | that order, "another form"; or a listed form that does the same in the "other code": alone it leaves at most 7 % in the mean and 12 % at most of that difference |
| two settings | 5 drawn pairs | as in PLAN_PARTS.md |
| a setting and a listed method in time | 5 | the same; of the method only the order is asked for, and only the order is claimed |
| a setting and an unlisted method in time | 4 | the same |
| three settings | 3 | as in PLAN_PARTS.md, second version |
| not in the list | 3 terms of the equations | not decided |
| another method of order 4 (the 3/8 rule) | 1 | not decided; or "nothing" if only rounding shows |
| time step, start | 1 each | said so |

7 and 12 % rather than 5 and 10: the listed method is there compared in another "code" than the one the tool uses.
**Passed if all 49 are met.** A wrong name is the worst miss and is said first. If it is not passed, it is not used for the third hidden trial.

## 2. The third hidden trial, in the other code

As PLAN_PARTS.md, part 2, with one command, once, and the answer committed before it is compared. New for a method in time:

| Hidden | Met if the answer is |
|---|---|
| a method of order 3 or 2 that is in the list | that order, and its form named or among those not told apart |
| one that is not in the list, or of which we have no table | that order, "another form"; or a listed form "or one that does the same". The second counts only if the hidden method's table is known and its first error is within 7 % of the named one's; if not known, **half met** |
| another method of order 4, or one that uses earlier steps | "not decided", or "nothing" if only rounding shows |

Beside another setting, the order is enough.

**Seen before.** A trial with seed 1 (the 23 pairs, triples and unlisted methods): 22 met. The miss: beside a change of the lapse's advection that made most of the difference, four listed forms were said for an unlisted one. Hence the rule that there only the order is claimed, and the criterion that asks for no more. A trial with seed 2 came after that change; 23 of 23 met.

**The second hidden run is no longer a test.** This version names it, "order 3, form Shu-Osher", 2.7 % left; its form was added because of it.
