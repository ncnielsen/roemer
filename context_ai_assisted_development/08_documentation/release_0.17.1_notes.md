The text below the line is that of the release page and, shortened, of the website's news. Released on 29 December 2026.

---

**Roemer 0.17.1: worldtubes with names of their own, and clearer warnings**

A small release. It repairs one command and makes three messages say what really happens. A run computes the same values as with 0.17.0, and its run files, checkpoints and output are read as before.

**Repaired**
- `roemer cce`, which carries a run's gravitational waves out to infinity, finds every worldtube in the output. When a run records two of them, each must have a name of its own, and 0.17.0 said of such a file that it had no worldtube. With 0.17.0 the name can be given by hand with `--series`.
- `roemer check` and the log of a run warn when the refinement boxes are asked to follow Proca stars, because those boxes stay where they are built.
- For a universe, `roemer check` and the log now say that a kept checkpoint cannot be continued. Before, the last line of the log promised that it could.

**The guide**
- Many pages are corrected after a review of the whole guide and website: names of keys, default values, the memory that a run needs, and what does not work yet.
- The program's own tests now read the guide's examples: every key must exist in its table, a complete run file must draw no warning, and every command and option must be there.

**Tested** on an RTX 4090: 303 GPU tests, 23 regression tests, 6 whole run files on both devices, and 51 tests of options and new parts, all passed. One more test measures the time that a star's matter costs on the card; it missed its limit by 0.2 percentage points, as with 0.17.0, and no run uses that number. Of the release integration test, the three runs that this release could touch were repeated: a single star, two black holes that meet head-on, and a black hole with a scalar field. On an RX 9070 XT, 258 of the 432 GPU tests have passed with version 0.17.0 and none failed; the others have not run yet.

The [changelog](https://github.com/ncnielsen/roemer/blob/main/CHANGELOG.md) has everything in detail, and [the guide](https://numericalsolution.com/docs/validation.html#known-limitations) lists the known limitations.
