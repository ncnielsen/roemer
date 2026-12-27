# The new names in code and on PyPI (D141, D142)

The last step of 0.17 before the release tests, branch `rebuild/names-0.17`, begun on 27 December 2026 from eedb5a67. It must come after every other branch, so what is delivered is not the change but a program that makes it on any state of
the branch: `tools/rename/`, removed again after use. Sections 1 to 4 were written before the program. Section 5 holds what came out.

## 1. What changes

| | Before | After |
|---|---|---|
| Rust, the core | `numerical_relativity::` | `roemer_core::` |
| Rust, the cards | `numerical_relativity_gpu::` | `roemer_gpu::` |
| Rust, the facade | `roemer::` | the same |
| PyPI | `numerical-relativity` with the code, and `roemer`, which only installs it | `roemer` with the code |
| Python | `import numerical_relativity` or `import roemer` | `import roemer`; the compiled part is `roemer._core` |
| Python's log | logger `"numerical_relativity"` | logger `"roemer"` |

The folder `packaging/pypi-roemer` goes; `python/python/roemer` holds what `python/python/numerical_relativity` held.

## 2. What stays

- **History:** changelog entries of released versions, reviews, handover, this folder, `benchmarks/results`, `benchmarks/release_records`, `benchmarks/regression/logs`, and `verification/`, whose texts and scripts say how a result was made.
- **Ordinary words:** "numerical-relativity software", the keyword `numerical-relativity` in the packages' descriptions.
- **The repository's address,** and everything that a run reads or writes. Section 5 says whether such a file holds an old name.

## 3. The program

`python3 tools/rename/rename.py` on a clean checkout: applies the hand-made edits (`edits.patch`), moves the Python package, replaces the names by rules, and then looks through every file for what is left. A place that no rule and no exception
knows is told with file and line. Nothing is written unless everything is known, so a stop leaves the checkout as it was. `--check` does the same without writing.

## 4. Criteria, fixed on 27 December 2026 before the program was written

| | Question | Criterion |
|---|---|---|
| N1 | Repeatable | it runs through on this branch and on `try/step10-0.17` (with this branch's commits missing there); run a second time on its own result it says that nothing is left to do or stops, and changes nothing |
| N2 | It stops | each of these, put into a checkout by hand, stops it with file and line and without a change: an old name used in a way no rule knows, a hand-edited line that has changed meanwhile, a checkout with uncommitted changes |
| N3 | Nothing forgotten | after it, a plain search finds the old names only where section 2 says; `numerical_relativity` is found nowhere in `solver`, `gpu`, `roemer`, `cluster`, `research`, `python`, `docs`, `.github`, `tools/stable-interface` except where a text tells a user of the old name |
| N4 | It compiles | `cargo check` of the workspace with tests and examples; `roemer-core` and `roemer` without `internals`; `roemer-gpu` with `emulate`; documentation tests of the guide |
| N5 | The interface | the recorded lists that the program renames are what `inventory.py` finds; between old and new the lists differ in the names only |
| N6 | No value changes | the golden runs on the processor, and the fast set of kernels on the processor (`emulate`), pass with nothing recorded anew |
| N7 | Python | the wheel builds, holds one top-level package `roemer`, and the Python tests pass with it; `import numerical_relativity` fails in a fresh environment |
| N8 | Upgrade | in a fresh environment with roemer 0.16.1 and numerical-relativity 0.16.1 from PyPI, `pip install` of the new wheel makes `import roemer` give the new version. Also tried: removing `numerical-relativity` afterwards, and before |

The version number stays 0.16.1 until the release, so for N8 the trial wheel is built with a number of its own, in a copy.

## 5. What came out

(filled in when it is done)
