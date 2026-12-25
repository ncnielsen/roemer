# The head-on case: why the radiated energy at r = 10 changed in 0.15

**First check, 25 December 2026: missed.** The rule was fixed on 24 December, before the run (`judge_first.py`): the old record's energy,
reweighted with the measured angular metric, had to come within 1 % of the new 1.13296e-4. It came to 1.16072e-4, 2.45 % away. The spacetime
is unchanged: tracks and horizon are equal to the last bit. The old value is 41 % larger than the new.

**Seen afterwards.** The rule put the weight in the wrong place. Ψ₄ changes by 1/g_θθ(t), and the energy is the time integral of |∫Ψ₄ dt|². The rule
divided each step of the energy by g_θθ², which is the same only if g_θθ does not change in time; it goes from 1.216 to 1.156. With the weight
inside the inner integral the old record gives a value 0.8 % from the new one. This was found with the answer known, so it does not count.

**The blind check, criteria before the runs.** Another collision (`blind.toml`: separation 3 in place of 2, sphere r = 12 in place of 10), first with
0.14.0. From that run alone `judge_blind.py predict` gives the energy that 0.15 must find; the prediction is committed. Then the run with 0.15.
Confirmed if 0.15's energy is within **1 %** of the prediction and tracks and horizon are equal to the last bit. One run of each; no second try.

*Note, before any result was looked at:* the first start of the 0.14.0 run was cut off by a time limit of 280 s set in the command that started it, near the
end of the run. Its output was not read; the run was started again from the beginning.

**Result of the blind check: confirmed.** 0.15 (71238d3d) gives 2.9373e-4; predicted from the 0.14.0 run alone were 2.9616e-4 (00b05397, committed before the
run), 0.83 % away, 1 % allowed. The old value was 3.9026e-4. Tracks and horizon are equal to the last bit (`prediction.txt`, `judgement.txt`).
So the change of the energy comes from the angular vectors of unit length; the spacetime is the same. The first check stays missed.
