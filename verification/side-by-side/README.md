# Side by side with another code: the form

The same problem in another public code, at its latest version, and in ours (D91, D93). One folder per problem, with a `PLAN.md` in these nine parts, committed before the judged runs:

1. **Question**: which failed comparison it serves, what each answer would mean for us.
2. **The other code**: name, repository, commit, date, licence, terms, how it was built. It is run as it is; only its settings change. It lives in `~/other-codes`, never here.
3. **The common problem**: data, grid (the same points), time step, schemes, floor.
4. **Every difference that remains**, each with what it can do to the numbers.
5. **What has been seen already**: every run made while setting up, with its numbers.
6. **The gate**: a short run that must agree before anything is judged. It tells a mistake in the set-up from a difference between the codes.
7. **The runs**: at least two spacings in both codes; a *matched* pair (everything equal that can be) and the other code with *its own recommended settings*. Hours.
8. **What is compared, predictions, criteria**: written before. Also what is *not* concluded.
9. **Stopping rules.**

Rules: differences are described in words; nobody writes our code with the other's source open; repairs come from equations and papers. The other code is a witness, not the truth: where both agree both can be wrong, so the paper or the exact solution keeps the last word.

Where two runs part, when and how: the tools in [trace](trace/README.md).
