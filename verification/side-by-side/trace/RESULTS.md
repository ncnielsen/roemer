# The proof: results

24 December 2026, on the laptop's processor, 22 seconds. Criteria: [PLAN.md](PLAN.md). Every number: [proof.json](proof.json).

**In short, for the Author.** By the criteria as they were written, the proof is **not passed**: 4 of 30 lines are missed, each in one criterion, the time. The tracer found the right place, part, point, field and time interval in every case, and stayed silent when nothing differed. The missed criterion foretells the time by a straight line and the wave turns before then. A second way of finding the time, without the tracer's code, agrees in all ten draws. The answer on the *shape* of a steady growth is weaker than it looks: see below.

| | Lines | Met | |
|---|---|---|---|
| none | 1 | 1 | the same in every bit |
| noise of 10⁻¹⁴ | 1 | 1 | largest difference 1.1 × 10⁻¹², nothing named |
| a, dissipation | 5 | 2 | a2, a4, a5 miss the time of the level 10⁻⁸: 0.1125, 0.075, 0.0625, foretold 0.072, 0.045, 0.041 |
| b1, each of nine terms, rates of one state | 9 | 9 | the right term and factor |
| b2, one term during the run | 5 | 4 | b2_5 misses the time of 10⁻⁸: 0.325, foretold 0.111 |
| c, the outer boundary | 1 | 1 | inward from the edge at 0.98 times the speed of light |
| d, a jump | 5 | 5 | right interval, point, field; size within 1 % |
| e, a jump on a steady growth | 3 | 3 | the same, and the growth |
| Added: time against a run with a tenth of the plant | 10 | 10 | the same saved step |

Before it, as a test: a state written and read back gives the evolution's own rates and its own next step to the last bit, in the wave (440 values) and in the box (536 558); the terms add up to the rates to 6 × 10⁻¹⁷ of the largest.

## What weakens it

- **The shape in a, b2 and e was not a blind test.** The plain fit gives the power 0.73 for dissipation and 1.43 for the part without derivatives, outside 0.75 to 1.25. Trial draws had shown that, and the *leading power*, which allows for a bend, was brought in for it before the proof. It gives 0.91 and 1.09. With the plain fit all of a and e, b2_2 and b2_3 would have missed as well.
- **The draws are less different than their number says.** The wave is the same in all of them, and a small plant gives the same curve at another height. So the trials had already shown most of these answers. A fresh proof needs another wave.
- **The power of the whole run is no source by itself.** A constant source gave from t^0.7 to t^1.3 over the whole of these runs. Only the start says "constant source".

## What follows

- For *jump*, *outer edge*, *same* and *which term*, the tracer did what was asked.
- For the time, a straight line from the start's rates is no forecast beyond a small part of the problem's own period.
- For a power of time, look at both fits, and do not tell t from t² by less than about half a power.
- Exponential growth was tried on invented series only, not on a run.
- Another code's state has not been read yet.
