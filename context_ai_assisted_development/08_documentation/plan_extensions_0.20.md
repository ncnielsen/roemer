# Extensions for 0.20: what is done, what is left, the final traits

Part N3 of [plan_after_0.18.md](plan_after_0.18.md); the design is section 3 of [plan_stable_interface.md](plan_stable_interface.md). This note compares
that design with the code of 30 December 2026 and fixes the traits before they are written.

## Done since the design

- **Matter is written once** (`PointMatter`). Its two functions are generic over the number type, so the program records their operations and makes the
  processor's loop and the card's kernel from one list, with the same bits. `stress_energy` of a `PointMatter` has the derivatives, a run file reaches the
  model on cards and blocks, and a `Matter` that only the processor can run is refused on a card by name. This replaces the text of the functions for the card
  (`device_source`) in the design: a second text could differ from the first, a recorded list cannot. No text is added.
- The entry of a matter model has no `gpu` flag; the program finds out by itself.
- The content of a file named by a key of type `File` belongs to the checkpoint's identity.
- An unknown key inside a table is refused by name when the table's row lists its keys.

## Left

1. Initial data get the whole refinement tree (`fill_tree`), run on boxes only, and have no `prepare` and no `inputs`.
2. The trait `Matter` gives `stress_energy` no derivatives.
3. Observers see the tree or nothing. There is no `View`.
4. Extensions cannot give data for stars, and their observers do not run beside stars on one grid.
5. A table without a list of its keys lets an unknown key through.
6. `Physics::setup_tree` hands out the whole tree.

## The final traits

```rust
pub trait InitialData: Send + Sync {
    fn describe(&self) -> String;
    fn inputs(&self) -> Vec<PathBuf> { vec![] }                       // their content belongs to the run's identity
    fn prepare(&mut self, run: &RunInfo) -> Result<()> { Ok(()) }     // once, before the first point
    fn at(&self, x: [f64; 3], p: &mut PointState) -> Result<()>;      // in any order, from many threads
    fn matter(&self) -> Option<Arc<dyn Matter>> { None }
    fn positions(&self) -> Vec<[f64; 3]> { vec![] }
    fn tracking_density(&self, matter: &[f64]) -> Option<f64> { None }
    fn far_metric(&self) -> Option<[f64; 6]> { None }
}

#[non_exhaustive]
pub struct PointState<'a> {
    pub gamma: [f64; 6], pub k: [f64; 6],       // flat and zero to begin with
    pub lapse: f64, pub shift: [f64; 3],        // 1 and 0; used if the entry says so
    pub matter: &'a mut [f64],                  // zero to begin with
    pub density: f64, pub pressure: f64, pub velocity: [f64; 3],   // of a fluid
}

pub trait Matter: Send + Sync {
    fn stress_energy(&self, p: &MatterPoint, d: &MatterDerivs) -> StressEnergy;
    // everything else as it is
}

pub trait Observer: Send {
    fn each_step(&self) -> bool { false }
    fn step(&mut self, t: f64, view: &View) -> Result<()> { Ok(()) }
    fn observe(&mut self, t: f64, view: &View) -> Result<Option<Vec<f64>>>;
    fn stop_request(&mut self) -> Option<String> { None }
    fn save(&self) -> Vec<f64> { vec![] }
    fn restore(&mut self, v: &[f64]) -> Result<()> { Ok(()) }
}
```

`View`: `levels`, `finest`, `spacing`, `dt`, `centre`, `tracked`, `sample(x, f)`, `sphere(radius, n_theta, f)`, `max(level, f)`, `sum(level, f)`, `total(f)`
(each place once, by its finest box). What is measured is a closure of a `Point`, such as `|p| p.matter[0].abs()`.

The first version of this note had a function `fields` in `Observer`, with which an observer declares what it reads. It is left out: the whole state comes to the
processor for every observation today, so the declaration would do nothing. It can be added later as a function with a default, without breaking an extension.

Decisions:

- **Who sets lapse and shift.** The entry's `Start` decides, and the program applies it: `Own` takes the data's, `Data` lets the run file choose, `Chosen`
  takes the run file's. Data that set a lapse or a shift under `Chosen` are refused, with the hint to say `Start::Own`.
- **The whole tree** remains for two of the program's own data, which cannot be asked point by point: FUKA's black hole, checked against the grid, and
  cosmology. It is a hidden function that carries no promise.
- **Sums do not depend on the cuts**, because the run holds the whole tree on the first computer when an observer looks, and each sum adds the slabs of a box
  in one fixed order, whatever the number of threads.
- **A table without a list of keys** is refused when the extension is registered.
- **Stars** of an extension run on boxes as `system = "fluid"`, on one level too, with the equation of state and the atmosphere of `[fluid]`.
  A tabulated equation of state is refused at first.
- The program's own observers keep the trait of the run's loop, renamed `StepObserver` and hidden.

## Criteria

Set before the code, and not changed afterwards.

1. The three examples of the design (`ring_wave`, `massive_scalar`, `peak`) run from a run file on the processor and on the emulated card, whole and in 1, 2
   and 4 blocks, and resumed in the middle: no value differs.
2. The same for the data of a star from an extension, with an observer.
3. An unknown key is refused by its name at any depth.
4. The repository's two extensions, `scalar_field` and `stationary_trumpet`, keep every bit.
5. Every regression test keeps its stored value.
6. Built-in matter is not slower on the processor (best of several timings, at most 3 % for noise).
7. A test compiles the examples of the guide's chapter.

## Results

Measured on 30 December 2026 on a laptop that other work kept busy, with emulated cards. Nothing here ran on a real card or a second computer.

1. Met. `ring_wave`, `massive_scalar` and `peak` from one run file (`roemer/examples/waves.rs`): on the processor, on a card whole, in 1, 2 and 4 blocks, each also stopped
   in the middle and resumed on the same device and on the processor. No value differs, in the series and in the whole state at the end.
2. Met. The star, with an observer that uses the whole view, in the same way. The two counts of ghost cells that fell back are left out, as in the tests of the built-in stars:
   runs in blocks do not count them. The program's own `kind = "stars"` gives the same spacetime, fluid and rows; only the place that the run follows differs, by
   less than 1e-4, because the program measures the radius of an extension's star from its density.
3. Met: in tables, in lists of tables, in tables inside them, in `[extension.NAME]`, and in the value of a key that takes anything.
4. Met. Program before against program after, for a run of each: rows, planes of fields and (for `scalar_field`) the whole state have the same bits.
5. The regression tests' stored values are untouched. Which have been run is in the report of this step.
6. Met. A boson star on two levels, best of 8 and of 7 runs in turn: 7.46 s against 7.58 s before, and 7.86 s against 7.98 s.
7. Met. The two programs of the chapter are compared word for word with the examples that a test compiles and runs, and its run files are read.

## Open

- A real card and two real computers.
- The boxes are filled on the first computer and sent from there; a second computer does not yet ask the data by itself. `at` allows it.
- For an observation the whole state of a card comes to the processor, whatever the observer reads.
- Stars of an extension with a tabulated equation of state, and matter of an extension beside a fluid, are refused.
