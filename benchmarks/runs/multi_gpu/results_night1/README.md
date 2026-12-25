# Times of runs at 0.004 M on one RTX 4090, 23 December 2026

`night1.sh` at 62dabdb (`plan_multi_gpu.md`, 4m and 4n), 00:43 to 01:46. Four coarse steps per phase, the first not counted.

- **Mark met:** the known run R1 (3043 s), predicted from its short pieces on the present tree, is 2785 s, 8.5 % low (mark: within 10 %).
  Part of the gap is known: that run also read the shift after every coarse step, 28 s here, and wrote output.
- **Every bit equal:** in all phases of R1 and A the present tree and the blocks end in identical states.
- **Whole runs of 250 M, evolution alone, in blocks:** R1 0.55 h (present tree 0.77 h), A 3.80 h (5.45 h).
- **B:** five of six phases ran, at 175 to 477 s per M. The last one, everything merged, was refused: it needs 25.42 GB and
  24.49 GB were free. So B has no whole time on one RTX 4090.
- The processor was busy with tests at a lower priority meanwhile. Consecutive steps agree within about 1 %.
- `parts_of_a_step.txt`: where a step of R1 spends its time (3c450bb). The blocks gain in the band filled from the parent.
