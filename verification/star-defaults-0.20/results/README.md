# Results
**Test 3, shocks, 2 January 2027, 00:47: passed**, by section 6 of [../PLAN.md](../PLAN.md); both forms share it ([shocks.txt](shocks.txt), program of commit 5b2b5cd5, one processor).

| Density against the exact solution, 400 cells | Defaults | WENO-Z | Change |
|---|---|---|---|
| two rarefactions | 0.0252 | 0.0164 | −35 % |
| blast wave 1 | 0.0324 | 0.0214 | −34 % |
| blast wave 2 | 0.1216 | 0.0947 | −22 % |
| two colliding shocks | 0.0325 | 0.0351 | **+8 %** (10 % allowed) |

The three shocks with a magnetic field are within their limits too, and none of the 27 sets of runs stopped. Colliding shocks are the one place where WENO-Z is worse. The prediction had been a miss there with 40 %.
