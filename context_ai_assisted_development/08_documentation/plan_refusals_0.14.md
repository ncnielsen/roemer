# Impossible run files are refused (0.14): marks and results

The faults were found by running them (review for the stable interface of 1.0). Marks fixed on 23 December 2026, before the code; a missed mark stays here.

## Marks

1. **Generalized harmonic and scalar–Gauss–Bonnet files.** Every number these two readers take is tried with a value that makes no sense (not finite,
   the wrong sign, not whole). Mark: all refused, and each message names the key, the value and what is allowed. A whole number written as `17.0`
   stays accepted.
   The largest `courant` is 0.7, not the main reader's 0.5: a gauge wave (13³ points, dissipation 0.1) ran 600 steps with 0.55, 0.6, 0.65 and 0.7,
   and stopped with values that are not finite with 0.8 (28 steps) and 1.0 (9 steps). The largest `dissipation` is 0.93/courant, where the time
   step itself becomes unstable (`run::runfile::check_evolution`), not the main reader's 1.
2. **Outputs of one path.** Two files of one `roemer run` whose outputs would have the same path: refused before anything runs. Mark: both files are
   named, no output is written, for any mixture of formulations.
3. **`t_end` that is not a whole number of steps.** Mark: the steps and every computed value are unchanged (0 values differ); the output and the log
   state the time reached; `roemer check` says it beforehand. When `t_end` is a whole number of steps, every text is unchanged.
4. **Bodies at one place.** Two punctures or stars at exactly the same position are refused, and so is a missing `position` with two or more bodies.
   Mark: for `punctures`, `xcts`, `stars`, `boson_star` and `proca_star`; one body without a position stays at the origin.
5. **`--help` and `--version`.** Mark: on standard output, exit code 0; a wrong call still ends with exit code 2.
6. **Nothing correct is refused.** Mark: of 159 run files of earlier releases and of the repository, every file read before is read now. Golden
   results unchanged.

## Amendment, before the code

- Mark 1, `courant`: a run with 0.75 finished after the mark was written, and it too ran its 600 steps. A limit of 0.7 would refuse a file that
  works, against mark 6. The limit is 0.75, the largest value that ran; 0.8 is the smallest that failed. The 0.7 of the first text was wrong.

## Results (23 December, on the processor, two threads)

1. **Met.** 59 impossible values in GH files and 59 in sGB files are refused, each with key and value. Before, 42 of the GH ones were accepted, and `levels = 1e30` in an
   sGB file ended the program with a panic. The limit of `dissipation`, 0.93/0.25 = 3.72, was tried afterwards: 1.0, 1.5, 2.5 and 3.5 ran 300 steps, 4.5
   stopped with values that are not finite after 25, and −0.1 after 255. Not refused: a negative `mu_l` or `mu_s`, and in a GH file an excision radius below the
   spin (both may run).
2. **Met,** for two main files, two GH files, and one of each. The same file given twice is still accepted.
3. **Met.** Two golden cases (`refined_tov`, 4.8 steps; `branch_courant`, 6.2) end beside their `t_end`; their recorded digests hold with every value unchanged. The
   digest takes the attribute `result` in its former wording, as only that text differs. 13 of the repository's own run files are such files.
4. **Met,** for the five kinds.
5. **Met.**
6. **Met as far as the files can be read here.** 159 files: the same answer before and after; 133 read, 26 stop at a table that is not on this computer. For those, the
   bodies' positions were looked at in the text: none is missing and no two are equal. The files were used once and are not kept (D65).

Kept instead: `run::runfile::every_key`, 26 small files that together use every key of the present format in the three readers (326 names, asked of the program itself).
The two files with a table are read only as far as the table, so the values of the neutrino keys are not tried there.
