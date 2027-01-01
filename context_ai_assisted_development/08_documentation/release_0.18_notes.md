The text below the line is that of the release page and, shortened, of the website's news. Released on 1 January 2027.

---

**Roemer 0.18.0: neutron stars and cosmology on two computers**

A run with neutron stars or of an expanding universe can now spread over the graphics cards of two computers, so it can be larger than one computer's memory allows. No value differs from a run on one card. RTX 50 cards compute stars correctly again.
Run files and checkpoints of 0.17 still work, and no default changes.

**If you have an RTX 50 card, read this first**
- Earlier versions, 0.17.1 included, computed stars with a magnetic field, with neutrinos or with the flux method HLLC wrongly on these cards. Repeat such runs. Black holes and waves without matter were not affected in our tests, and no older card was.

**New**
- **Two computers for neutron stars and cosmology:** `[device] computers` takes stars with magnetic fields, tables and neutrinos, boxes that move and merge, and universes. The gain is room, not speed: at the sizes we measured, two computers were no faster than one, and slower for stars.
- **A spinning black hole keeps its mass with the CCZ4 equations** if you set `[evolution.damping] kappa3 = 0.5`: at most 0.07 % was lost to t = 399 M. With 1, still the default, the same hole loses 3.4 % by t = 101 M; `roemer check` warns.
- **More accurate gravity inside stars on refined grids:** `[fluid] coupling = "fourth_order"`. A step takes 1.4 times as long on an RTX 4090, and gas close to a black hole's centre is treated worse, so it is off unless you ask for it.
- **An outer edge that disturbs a hole at rest less:** `[boundary] fall_off = 3.0`. The errors at the horizon were 17 to 213 times smaller. A star missed one of its criteria, so this too is an option.
- Five more warnings from `roemer check` about limits that our own runs have shown.

**Better**
- Stars on refined grids need less memory on one card, with the same values.
- Stars on cards of different speeds: the faster card gets the larger part.
- A generalized harmonic run whose spatial metric is no longer valid ends with a message, where it could go on to its end before.

**What you have to change**
- **Rust 1.89** is needed. It is needed for 0.17.1 as well, which promises 1.88 but cannot be built with it.
- **In your own Rust code:** a `Damping` or a `FluidOptions` written out field by field needs the new fields `kappa3` and `coupling`.
- **Two computers** need the same version of Roemer on both.

**Known limitations**
- What has run on two real computers: black holes, two neutron stars, a magnetised star with a table and neutrinos, and a universe. Boxes that move and merge were tested in emulation only.
- On an AMD RX 9070 XT 476 tests of a version shortly before this one passed. Twenty-two more did not finish or did not run there, and none gave a wrong value.
- With the gravity option, gas around a puncture misses its criterion at both spacings we tried.
- One speed test misses its criterion, as in 0.17: the time predicted for a step of a star with M1 neutrinos is 15.2 % too low, where 15 % is allowed. No run uses this number.
- Several comparisons with published neutron stars still fail: [what fails, and by how much](https://numericalsolution.com/verification/papers-neutron-stars.html).
- [All known limitations](https://numericalsolution.com/docs/known-limitations.html) are in the guide.

**Tested on an NVIDIA RTX 4090:** 337 GPU tests, 23 regression tests, 7 whole run files on both devices, 56 tests of options and new parts, and the release integration test with 48 quantities within tolerance, all passed.

Everything in detail: [changelog](https://github.com/ncnielsen/roemer/blob/main/CHANGELOG.md).
