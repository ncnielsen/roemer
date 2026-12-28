The text below the line is that of the release page and, shortened, of the website's news. Released on 28 December 2026.

---

**Roemer 0.17.0: every equation written once, and a new run-file format**

The inside of the program is rebuilt. Processors, NVIDIA and AMD cards take the spacetime's equations from one text, and a time step is one list of operations that is checked before the first step. Results stay the same to the last bit, but for the repairs and the two new defaults below.
**This version does not read run files and checkpoints of older versions, and Rust code needs new names.** Finish a run with the version that began it.

**Faster and smaller, with the same values**
- On one processor core with AVX2 the spacetime's equations take about a third of the time (Z4c 3.6 times faster, CCZ4 3.2, generalized harmonic 2.6), and the curvature from which waves are read a tenth.
- A step of a spacetime without matter is 1.16 to 1.28 times as fast on an RTX 4090 and 1.31 to 1.45 times on an RX 9070 XT (measured with development versions).
- Runs without matter take a quarter to a third less of a card's memory: one grid of 289³ points needs 17.3 GB instead of 25.8 and fits on a card of 24 GB.
- Two neutron stars on seven levels start with 25.2 GB instead of 41.4 (calculated by `roemer check`), and a step of a star on refined boxes takes 13 % less time on an RTX 4090 for that reason alone.

**New**
- Your own matter is written once, in Rust, as functions of a point, and runs on the processor and on cards. An extension brings it to run files with one entry.
- `roemer check` names every mistake of a run file at once, and `--full` prints the file with every default written out.
- A run says which masses it starts from, and warns when a star does not get the mass asked for or when a black hole shrinks.
- An option for neutrinos in very dense matter: `nucleon_blocking = "both"`.

**Repaired**
- A black hole together with a field (Maxwell, scalar, complex scalar, Proca) could end in values that are not numbers beside the puncture.
- What the observers write beside a puncture could hold such values too.
- Matter of your own was given a wrong place on boxes that are not centred on (0, 0, 0).
- The solver for boson stars with a thin wall could leave out a star without an error, or give one twice.

**What you have to change**
- **Run files:** only format 4 is read. A file begins with `format = 4`, `defaults = "0.17"` and `system = "vacuum"` (or `"fluid"`, `"complex_scalar"`, `"proca"`, `"cosmology"`, `"scalar_gauss_bonnet"`). Nothing rewrites old files; `roemer check` names each key that is missing or unknown. See [Run files](https://numericalsolution.com/docs/run-files.html).
- **Two new defaults:** punctures start with the lapse `"pre_collapsed"`, and with `formulation = "gh"` the damping `gamma0` is 1/mass. `defaults = "0.16"` keeps the old ones.
- **Rust:** `numerical_relativity::` is `roemer_core::`, and `numerical_relativity_gpu::` is `roemer_gpu::`. `PointMatter` replaces `GpuMatter`.
- **Python:** `pip uninstall numerical-relativity roemer`, then `pip install roemer`, and `import roemer`. The project `numerical-relativity` gets no new versions.

**Known limitations**
- With `formulation = "ccz4"` a spinning black hole can shrink and disappear (seen in one run). Do not use CCZ4 for spinning holes. The default, Z4c, kept the mass in the same run.
- Neutrino rates in very dense matter are partly too large unless the new option is set; the option has not run in a merger.
- Stars on several cards were tested in emulation only with this version, and no run on two computers has been made with it.
- The whole GPU suite has not run on an AMD card with this version. Parts of it were compared there during the development, with no value different.
- What 0.16 lists still holds where it is not repaired above: [all known limitations](https://numericalsolution.com/docs/validation.html#known-limitations).

**Tested on NVIDIA RTX 4090 cards:** 303 GPU tests, 23 regression tests, 6 whole run files on both devices, 51 tests of options and new parts, and the release integration test with 37 quantities within tolerance, all passed. One more test, a measurement of speed for a number that no run uses, missed its limit by 0.2 percentage points.

Everything in detail: [changelog](https://github.com/ncnielsen/roemer/blob/main/CHANGELOG.md).
