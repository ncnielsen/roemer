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
