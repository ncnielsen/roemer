# The rule for naming what parts two runs of another code

24 December 2026. For `name_parts.py`. Written after the first hidden trial ([RESULTS_READ_ET.md](RESULTS_READ_ET.md)), where a small known difference between the codes kept the right part from being named.

**In short, for the Author.** Two runs of the same other code are compared with each other, never with Roemer. Roemer only says what each setting *would* do. The answer is: nothing, one part, two parts, another start, another time step, another grid, or not decided. A part is named only when Roemer's own run with that setting gives the difference to 5 %.

## Known differences, and what is done about them

| Known between that code and ours | What is done | Why it is enough |
|---|---|---|
| Everything the two runs share | the difference B − A is taken, so it drops out | what stays is how strongly it changes the *effect* of a setting: 6 × 10⁻⁹ of a field's size over the 20 steps, against what the setting does |
| **The trace of Ã** is zero after their step | it is looked at in A. If it is below 10⁻¹⁴, Roemer's runs take it out after every step as well (in the tool, not in the solver) | with it, dissipation leaves 1 % in place of 14.5 % |
| **φ is evolved there, χ here** | χ is left out of the comparison: dissipation acts on φ there | the other fields feel it only through the shared difference in the first line |
| No Θ there | left out; Roemer runs BSSN | |
| Rounding | measured in the difference itself, from its shortest waves, and taken off; a field that does not rise five times above it is not used | a setting acts on a resolved wave in long waves only |

**Not allowed for:** differences of another order (`fdOrder`). There φ and χ part at the size of the effect itself, so Roemer cannot say what it would do. The answer is then *not decided*.

## The steps

1. Another grid, another start (by more than 10⁻¹³ of a field's size) or another time step is said at once, and nothing else is looked for.
2. **Nothing:** the runs are equal in every bit, or no field rises above rounding at steps 1, 2, 5, 10, 20. In the second case the page says how large each setting would have to be to be seen.
3. **One part:** Roemer runs with each setting of the list, its number found by repeated straight lines. A part is named if it leaves at most 5 % in the mean over fields and times and at most 10 % in any of them, and the next best kind leaves three times as much.
4. **Two parts,** only if no single one passes: the same limits for the best pair, three times better than the next pair, and each of the two must take away more than 5 %. Every field at every time counts the same, so a small part is seen where the large one does not reach.
5. **Hints,** at most three, one after the other: if a further part, a change of the time integration included, takes away two thirds of what is left, and twice as much as any other kind, it is mentioned. Hints are not part of the answer.
   **What could hide:** for every setting that is not named the page gives the number up to which it could be there unnoticed, that is, make less than 30 % of the difference in every field at every time. Dissipation, whose effect is some 10⁻¹⁰, can hide entirely under a change of the gauge, whose effect is some 10⁻³ or more.
6. Otherwise **not decided,** with the nearest ones and what they leave.

## The list

Dissipation; damping of the shift; coefficient of Γ̃ in the shift's rate; power of the lapse in it; coefficient and power of the lapse in the slicing; advection of the lapse; advection of the shift; time integration of order 3 or 2.

**Time integration has several forms.** "Order 3" is not one method: methods of the same order do different things at the size of their own error, and that error is just what is compared. So the list holds the methods in use, by their tables: order 3 by Kutta, Heun, Ralston, Shu and Osher, and SSP(4,3); order 2 by the midpoint, Heun and Ralston (sources in [PLAN_FORMS.md](PLAN_FORMS.md)).
Each is tried like any other part. The answers are:

- **"order 3, form X, or one that does the same":** X alone passes the limits;
- **"order 3, form not told apart":** several forms of that order do nearly as well;
- **"order 3, another form than the listed ones":** no listed form passes, but some method of that order does. This can be tried without knowing the method. The first error of any method of order 3 is a sum of four terms, of order 2 of two; a mixture of the classical method and four (two) listed ones, with free weights, reaches them all. `test_name_parts.py` checks this.
  Four free numbers fit more easily than one, so this is tried only when no single part passes. If a pair passes as well, one of the two must leave three times less than the other, or it is not decided.
- **beside another setting, only the order:** "order 3, form not certain". The limits are shares of the whole difference. If the other setting makes most of it, 5 % of the whole is far more than what parts one form from the next.

**Not in the list:** another method of order 4, whose error has nine terms; methods that use earlier steps.
A is taken to run with the classical method of order 4.

What another setting does cannot be named. It should come out as *not decided*; that it can never come out as a pair of listed parts is not proven, only tried.
