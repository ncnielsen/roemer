# Result: failed, 7 of 8 numbers agree

Judged once on 24 December 2026, by the criteria of db774a65; our stars were stored in 5e029954 before the table was read. Output of the judge: `judge.txt`.

| Star | M | N | r₉₉ | C = M/r₉₉ |
|---|---|---|---|---|
| σ₀ = 0.06, printed | 10.43 | 65.9 | 31.7 | 0.33 |
| ours | 10.4287 | 65.883 | 31.748 | 0.3285 |
| σ₀ = 0.08, printed | 5.65 | 26.1 | 17.9 | 0.31 |
| ours | 5.6517 | 26.104 | 17.933 | **0.3152** |

**The miss.** Our compactness of the second star, 0.31516, rounds to 0.32 where the paper prints 0.31: 0.516 units of the last digit away, 0.5 allowed. Mass, boson number and radius of both stars agree.

**What the printed numbers allow.** The printed M and r₉₉ of that star, each with its rounding, give C between 0.3145 and 0.3168. Below 0.315 the paper's 0.31 would be right, and that lies inside this range; most of the range rounds to 0.32. So the table alone does not say which side is off. Computing the star with a second code would.

The verdict stays failed: all eight numbers had to agree.
