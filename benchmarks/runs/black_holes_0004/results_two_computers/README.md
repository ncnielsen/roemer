# Our own two computers: the measured times

25 December 2026, 17:13 to 18:24, by `../PLAN.md` ("Our own two computers"). An RTX 4090 and an RX 9070 XT, each in its own computer, joined by a cable of 2.5 Gbit/s. Commit 5364651d020b
(version 0.15.0, development), the same on both. Both cards were idle before, and other work on the first computer's processor was paused. All numbers: `times.jsonl`.

| Grid | Cards | Per M, first to last phase | Whole run, 250 M, evolution alone | Calculated before |
|---|---|---|---|---|
| A | RTX 4090, the ordinary way | 25.5 to 107.0 s | 3.84 h | |
| A | RTX 4090, in blocks | 25.4 to 106.2 s | 3.81 h | |
| A | both | 22.2 to 106.5 s | **3.68 h** | 3.8 h |
| B | RTX 4090, in blocks | 176.1 s, first phase only | | |
| B | both | 145.8 to 664.2 s | **23.95 h** | 23.1 h |

- **K1 met.** The run of known time (60 M of R1) took 286.2 s on one card and 288.5 s on both; from single steps 281 s (-1.7 %) and 290 s (+0.5 %), 10 % allowed. So whole times may be given for one card and for both.
- **K2 met.** The counted steps of every phase agree within 1.2 %; all values are finite.
- **K3 met.** Wherever a phase ran in more than one way, the digests are equal: R1 (2 phases) and A (7) on one card both ways and on both computers, B's first phase on one and on both. B's later phases ran on both computers only, so there is nothing to compare them with.
- **What the second card gives.** With B, which the RTX 4090 alone does not hold to the end, the whole run becomes possible; its first phase is 1.21 times as fast. With A almost nothing: 4 %. Its boxes are small.
- **Not measured:** B with four levels merged (it lasts no time in the sum), and B's phases with one to three levels merged on one card in this session. The program refused them because it had not given back the memory of the phase before (12.44 GB free). That is a fault of the measuring program; each phase alone fits.
- **The horizon.** Read, found and measured at every phase: 0.3 to 2.0 s per output for A, 9 to 17 s for B on both computers, nearly all of it copying.
