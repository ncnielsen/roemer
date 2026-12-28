# One table of run-file keys: the old reader and the new one compared (26 December 2026)

Step 2 of `design_run_file_format_4.md` (section 7), for format 3. The old reader is that of commit 92c18140, the new one reads
`solver/src/run/registry/table.rs` through `File` and `Keys` in `registry/keys.rs`.

**How.** `solver/examples/run_file_readings.rs`, built once with each reader, read the 216 run files that git holds: as they are, and changed in one
place at a time (a key left out, a key given other values, a key added). For each reading it writes a digest of every setting, or the refusal. Changes of
two keys at once are not covered.

    run_file_readings OUT.tsv FILES…

**Outcome.** 223,040 readings by each reader.

| | files as they are | changed files |
|---|---|---|
| read by both, every setting the same | 199 | 24,829 |
| read by both, a setting different | 0 | 0 |
| refused by both | 17 | 196,383 |
| read by the old, refused by the new | 0 | 1,612 |
| refused by the old, read by the new | 0 | 0 |

The 17 files: 15 of `stationary_trumpet`, a kind that an example program registers and the reader itself does not know, and `star_leakage` and `star_table`, which name an equation
of state that is not there.

**What the new reader refuses and the old one read,** in changed files only:

- numbers that are not finite (`nan`, `inf`), for any key. `r_out` of `constraints` and `max_separation` of `horizon` may be `inf`, as before.
- `[gauge] initial = ""`, which was read as if the key were not given.
- `cce_worldtube` without `radius`, with a radius of 0 or less, or with `l_max` below 4. The old program refused these at the start of the run.

Not among the changed files, found by reading: `dissipation_shift_weight = " 8/3 "` with blanks around the fraction is refused; a format-2 file gets one note for a key
without effect where it got two.
