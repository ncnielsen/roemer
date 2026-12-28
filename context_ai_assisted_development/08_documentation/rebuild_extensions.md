# Extensions as point functions (RW-12)

Part of [`plan_rebuild_0.17.md`](plan_rebuild_0.17.md), branch `rebuild/extensions-0.17`, planned on 28 December 2026 from
`rebuild/equations-matter-0.17`. Sections 1 to 8 were written before any program of this step. Section 9 holds what comes out.

## 1. How it is today

An extension can bring a matter model (`Matter`): two functions of `f64` that are called at every grid point. On the processor that is slower
than a built-in model, whose equations are carried out for many points at once. On a card it does not run from a run file at all: the author would write the
same physics a second time in CUDA C (`GpuMatter`), and even then only a program of their own could use it, because `roemer` recognises the built-in models only.
Only first derivatives are given, so a wave equation needs five fields where two would do, and nobody measures the constraint that this adds (FLD-4).

The built-in models have since been written once over the number type `Real`, and their operations are recorded and printed for a card. An extension gets the same.

## 2. What an author writes

A trait `PointMatter`: the fields, the stress-energy at a point, the rates of the fields at a point. Everything a point knows comes in one argument, `Near`:

| | |
|---|---|
| `at.f(i)`, `at.d(i)`, `at.dd(i, a, b)` | field i, its first derivatives, its second derivatives |
| `at.alpha`, `at.beta`, `at.k`, `at.gamma(a, b)` | lapse, shift, K, γ_ab |
| `at.dalpha`, `at.dbeta`, `at.dgamma(c, a, b)` | their first derivatives |
| `at.up(a, b)`, `at.sqrt_det()`, `at.christoffel(c, a, b)` | γ^ab, √γ, Γ^c_ab |
| `at.dot(&v, &w)`, `at.along_shift(&v)`, `at.laplacian(i)` | γ^ab v_a w_b, β^a v_a, γ^ab D_aD_b of field i |
| `at.stress_energy(rho, s_i, s_ij)` | the four sources of gravity, with the trace S worked out from S_ij |

What is not used costs nothing: only recorded operations that a result needs are carried out.

`T` has + − × ÷, `sqrt`, `abs`, `max`, `exp`, `ln`, comparisons, and `choose(mask, a, b)` in the place of `if`. An `if` on a field's value does not compile. The model's own parameters are ordinary `f64` and enter through `T::c`.

The whole program, 49 lines without the empty ones (84 if `rustfmt` breaks the short functions into three lines each):

```rust
//! A real scalar field with mass, for ordinary run files, on the processor and on cards.
use roemer::extension::*;
use std::sync::Arc;

/// ∇²φ = m²φ, with Π = (∂_t φ − β^a ∂_a φ)/α.
struct Scalar { m: f64 }

impl PointMatter for Scalar {
    fn name(&self) -> &str { "massive-scalar" }
    fn field_names(&self) -> &[&'static str] { &["phi", "pi"] }

    fn stress_energy<T: Real>(&self, at: &Near<T>) -> StressEnergy<T> {
        let (phi, pi, dphi) = (at.f(0), at.f(1), at.d(0));
        let half = T::c(0.5);
        let potential = T::c(self.m * self.m) * phi * phi;
        let (kinetic, gradient) = (pi * pi, at.dot(&dphi, &dphi));
        let l = half * (kinetic - gradient - potential);
        let rho = half * (kinetic + gradient + potential);
        at.stress_energy(rho, dphi.map(|d| -pi * d), |a, b| dphi[a] * dphi[b] + at.gamma(a, b) * l)
    }

    fn rates<T: Real>(&self, at: &Near<T>, out: &mut [T]) {
        let (phi, pi, dphi, dpi) = (at.f(0), at.f(1), at.d(0), at.d(1));
        out[0] = at.along_shift(&dphi) + at.alpha * pi;
        out[1] = at.along_shift(&dpi)
            + at.alpha * (at.k * pi + at.laplacian(0) - T::c(self.m * self.m) * phi)
            + at.dot(&at.dalpha, &dphi);
    }
}

/// φ = A exp(−r²), at rest, in flat space.
struct Pulse { amplitude: f64 }

impl InitialData for Pulse {
    fn describe(&self) -> String { format!("a pulse of the scalar field, A = {}", self.amplitude) }
    fn fill_tree(&self, r: &mut RefinedTree, _cx: &FillCx) -> Result<()> {
        r.fill_flat();
        r.fill_matter(|x, f| f[0] = self.amplitude * (-(x[0] * x[0] + x[1] * x[1] + x[2] * x[2])).exp());
        Ok(())
    }
}

const MASS: &[KeySpec] = &[KeySpec::new("mass", KeyType::Number).from(0.0).required().doc("m, in 1/M")];
const AMPLITUDE: &[KeySpec] = &[KeySpec::new("amplitude", KeyType::Number).or(1e-3).doc("A")];

struct ScalarField;

impl Extension for ScalarField {
    fn name(&self) -> &'static str { "scalar" }
    fn about(&self) -> &'static str { "a real scalar field with mass" }
    fn register(&self, r: &mut Registry) -> Result<()> {
        r.matter(MatterEntry::new("scalar", |t| Ok(Arc::new(Scalar { m: number(t, "mass") }))).keys(MASS))?;
        r.initial_data(InitialDataEntry::new("pulse", |t| Ok(Box::new(Pulse { amplitude: number(t, "amplitude") }))).keys(AMPLITUDE))
    }
}

fn main() -> std::process::ExitCode {
    roemer::cli::main_with(std::env::args().skip(1).collect(), &[&ScalarField])
}
```

and in the run file, with nothing said about the hardware beyond `[device]`, as in every run file:

```toml
system = "vacuum"
[extension.scalar]
mass = 0.5
[initial_data]
kind = "scalar:pulse"
amplitude = 1e-3
```

**Before**, for the same field: a page of Rust for the model with five fields φ, Π, Ψ_a (98 lines in `solver/tests/user_matter_scalar_field.rs`, the inverse metric and its derivatives by hand),
the same again in CUDA C (47 lines), a type for the table that only hands over the model, `.gpu(true)` on two entries, which would not be true, and no run on a card from a run file.

**Names.** `PointMatter` is what people write. `Matter` stays what the grid holds; every `PointMatter` is a `Matter` by itself, so `Arc::new(Scalar { .. })` goes wherever a `Matter` goes today. `roemer::extension` gathers what an extension needs, for one `use`.

## 3. How it works

When a grid gets the model, the two functions are run once with the recorder. The result is a list of operations whose inputs are the numbers of `Near`. The list, not the type, is
what the rest of the program sees: it is put into the list of the spacetime, carried out on the processor for many points at once, and printed for the card. Two consequences:

- Two models are the same if their lists are the same. So another mass in one box is refused; today only names and fields are compared.
- The list travels inside the kernels' source, to every card, with no need for the receiver to know the model. (Matter of an extension on two *computers* stays refused, as for the built-in models except Maxwell.)

The outer edge (`radiative(i)`: value far away and speed, by default 0 and 1) becomes two numbers in the text.

## 4. What needs more than a point

An implementation of `Matter` itself, with functions of `f64` that may do anything, goes on as now, on the processor. The same for an extension that changes the tree or observes. When a card is asked for, the run is refused when the file is read:

```text
roemer: my.toml: [device] kind = "gpu": the matter "own-light" of [extension.light] is a `Matter` with functions of its own, which run on the
processor only. Write it as a `PointMatter` to run on a card, or choose kind = "cpu".
```

**Not offered:** the place and the time in `Near`. No built-in model uses them; and `MatterPoint::x`, which exists today, counts from the centre of the *box*, not of the run, on refinement boxes,
so a model that used it would be wrong there. Tables, loops that end by the data, stencils of one's own: not in this step.

## 5. What changes for users (all Breaking entries say what to do)

1. `GpuMatter`, `verify_matter`, `builtin_gpu_matter` and the `with_matter` functions of the card's evolvers that take one leave the public interface: write a `PointMatter`, nothing else. (FLD-6 goes with them.)
2. `.gpu(true)` on an extension's `InitialDataEntry` and `SectionEntry` goes: the program sees itself whether the matter can run on a card. Delete the call.
3. Everything else stays: a `Matter` written for 0.16 compiles unchanged; run files are the same.

## 6. Parts, each to be merged alone

| | Part | Waits for |
|---|---|---|
| A | `PointMatter`, `Near`, the recorded list, the processor; the stress-energy in the constraints, which now needs derivatives | nothing |
| B | The card: one card, blocks, slabs, several cards | A |
| C | `MatterEntry`, `roemer::extension`, `fill_flat`, `fill_matter`, `number`, the refusal; the guide's two chapters; the example as a program that the tests run | B |
| D | `exp` and `ln` in the list, by the software's own functions, which are the same on both devices | A |
| E | The built-in models through the same trait; the enum `Written` and their CUDA by hand go | the end of the work on `rebuild/equations-matter-0.17` and its measurement on real cards |
| F | Constraints of a field (FLD-4): optional names and a point function; one observer kind that writes the root mean square and the largest value of each. Built-in models get theirs. No existing output changes | the sampler of `rebuild/observers-once-0.17` |

## 7. What an extension's observers need from the sampler (nothing is changed there by this step)

1. **Fields by name** on a sphere, a plane, a box or a level, in the coordinates of the run, in the place of `SystemView::Tree` and `raw()` with an offset. Then `SystemView` can leave the interface.
2. **A point function of `Near<f64>`**, evaluated at the points that a place needs: this is part F, and an author's own energy density. The sampler has to supply the first and second derivatives, so the points around, too.
3. **The matter's source by the same way.** ρ, S_a and S_ab of a `PointMatter` may contain derivatives. Where the sampler holds a source as a function of `MatterPoint`, it needs one of `Near`.
4. Observers read the host's copy, so no kernel is needed.
5. The last horizon handed to an observer belongs in the checkpoint (RUNL-16). That changes what the file contains and is decided there.

## 8. Criteria, fixed on 28 December before any program of this step ran

| | Question | Criterion |
|---|---|---|
| E1 | Same bits on all hardware? | the example, a copy of the built-in complex scalar and one of the Proca field written as an extension would: 0 values differ between the processor and the emulated card, on one card, in slabs, in blocks and on 2 and 4 cards, with the text for NVIDIA and the one for AMD; random fields with χ ≤ 0, zero shift and numbers of 10^−310 to 10^290 among them. Two NaN count as the same |
| E2 | Does an extension see what a built-in model sees? | the two copies give the bits of the built-in models: 0 differ |
| E3 | Is the example's physics right? | (a) flat space, frozen gauge, periodic box, a standing wave with ω² = k² + m²: the error falls with an order of at least 3.5 between 33, 49 and 65 points; (b) near a black hole, against the built-in complex scalar with the same mass and no imaginary part: the difference in φ falls with an order of at least 3 over three spacings |
| E4 | Speed | processor, one core, 65³, in turns, medians: the example at least 1.25 times as fast as the same functions called at each point; the copy of the complex scalar at least 0.98 of the built-in one. Recording: at most 50 ms for each model of E1. Real cards (RTX 4090, RX 9070 XT): the copy at least 0.98 of the built-in one, 65³ and 129³ |
| E5 | Recorded results | golden runs, the emulated card's and the checkpoints of old versions pass; nothing recorded anew |
| E6 | From a run file | the example runs on the processor, on one emulated card and on two, is stopped and resumed, and gives the same series and final state in every bit; `roemer check` names the matter and counts its fields |
| E7 | Refusals | a `Matter` of one's own on a card; two boxes with different masses; two pieces that both bring matter; more than 32 fields: each has a test and names the piece and what to do |
| E8 | The example | at most 60 lines without the empty ones, short functions on one line as above; the guide shows the file that the tests compile and run |
| E9 | Nothing silent | an `if` on a field's value does not compile (a test holds that) |
| E10 | What exists | `registry_extension.rs` and `user_matter_scalar_field.rs` pass with no change but the deletion of `.gpu(..)`; the list of the interface changes only as in section 5 |
| E11 | Cost for the source | no new exception of the layers; the build of the solver at most 5 % longer; after part E fewer lines than before, tests apart |

Rules: a part that misses E1, E2 or E5 is not merged. A missed speed is reported and left to the Author. If a copy misses the processor's 0.98 because the operations stand in another order, that is said with the number and not tuned away in the test.

**Tried beforehand** in a small program of its own outside the repository: the example's two functions compile over `Real` as they stand; every `PointMatter` can be a `Matter` beside types that implement `Matter` by hand; and with m = 0 the example agrees with the formulas of the built-in scalar field at 1,000 random points to 2 × 10^−16.
Not tried yet: the rest of the example (`MatterEntry`, `fill_flat`, `fill_matter`, `number`), which does not exist.

## 9. Results

28 December. The Author's decisions are D144 in the distribution plan: `PointMatter` with `Near` beside `Matter`, second derivatives from the start, the old card interface
leaves, no place and no time in `Near` for now.

| | Result |
|---|---|
| E1 | processor and emulated card: 0 values differ for five models (the example, the two copies, one of three decaying fields, one without fields): right-hand sides with χ ≤ 0, no shift and numbers of 10^−310 to 10^290; a whole step on one card, with the text for NVIDIA and the one for AMD, in slabs, and in blocks on 1, 2 and 4 cards. In the whole step the largest numbers and χ < 0.1 stand in one corner of the box, because they spread and leave nothing to compare; at least 96 % of the values are finite. Real cards, each alone in its computer: 0 differ on the RX 9070 XT (commit ed92efb5) and on the RTX 4090 (46675879), on one card, in slabs and in blocks on that card; blocks on several real cards are not tested |
| E2 | the copies of the solitonic scalar and of the Proca field give the bits of the built-in models: 0 values differ in 24 cases (two boundaries, with and without dissipation, two floors of χ, usual and extreme numbers); the recorded list gives the bits of the functions called at each point |
| E3 | (a) orders 3.98 and 3.98; (b) 3.06 and 3.82, the largest difference of φ 1.0 % at 65 points |
| E4 | processor, before the merges with the other branches: the example 1.83 times as fast as its functions called at each point; the copies 0.996 and 1.007 of the built-in models; written down in 1.0, 4.3 and 4.4 ms. Real cards: below; met by the solitonic field on both cards, both models printed; Proca met on the RX 9070 XT with the form chosen afterwards, **missed on the RTX 4090** |
| E5 | `golden_runs` 18 of 18, nothing recorded anew; the emulated card's: before the merge into the release branch |
| E6 | the guide's program: the same series and final state in every bit on the processor, one emulated card and two, and stopped on each and resumed on each |
| E7 | each refusal has a test and names the piece |
| E8 | 49 lines; a test compares the guide's text with the file |
| E9 | a comparison gives a mask, which `if` does not take |
| E10 | `registry_extension.rs` and `user_matter_scalar_field.rs` pass, with the deletion of `.gpu(..)` only. The interface's list: 129 differences, recorded; what leaves is in the changelog under Breaking |
| E11 | no new exception of the layers. Build of the core crate alone, release without link-time optimisation, two threads, before (commit 40fcf4c0) and after (3c0631da) in turn on a laptop with other work on it: 115.8, 115.7, 111.9 s and 117.0, 121.4, 129.5 s; medians 115.7 and 121.4 s, **4.96 % longer, met with nothing to spare**. The compiler's own processor time: medians 199.1 and 206.1 s, 3.5 % longer. The runs of one state differ by up to 11 %, so three runs do not tell 4 % from 6 % |

Part D: `exp` and `ln` are the two functions that the equation of state had, moved to the number type, so the list, the kernels and the fluid use the same. They differ from the standard library's by at most 1 unit in the last place (for ln: of the larger of 1 and |ln x|) between 10^−307 and 10^307.

Found by the tests on the way: the place `x` given to a user's `Matter` was counted from the middle of its box (repaired apart, on `fix/matter-place-0.17`); a `MatterEntry`'s
table counted as present in files that do not have it; the first version of the test on cards compared fields that were not numbers any more, and says now how many are finite.

### What E4 compares on real cards (written on 28 December, before any of these measurements)

The test is `point_functions_speed`: a step with the built-in model and one with its copy written as an extension, in turns, medians, 65³ and 129³, on the RTX 4090 and the RX 9070 XT.

- **Solitonic scalar field.** Built-in model and copy, with 10 fields each, are both printed in one text with the spacetime's equations. The measurement of commit ed92efb5 counts for E4.
- **Proca field, commit ed92efb5.** Both have a text of their own before the spacetime's, so the ratio compares the copy with the same text of the built-in model. It says nothing about the kernels by hand.
- **Proca field, after the join with `rebuild/equations-matter-0.17`.** The built-in model keeps its kernels by hand on cards; the text of its own stays for models of extensions with more than 10 fields. The ratio then compares the copy with the kernels by hand. This is the measurement that counts for E4, on both cards.

The criterion stays 0.98. A miss is recorded here and left to the Author, and nothing on the card's side is changed to make the Proca copy faster. The time of the first step, which compiles the kernels, is written down as information.

### Results on real cards

RX 9070 XT, commit ed92efb5, 28 December:

| | built in, ns a point and step | copy | copy / built in, as fast (criterion 0.98) | first step, built in and copy |
|---|---|---|---|---|
| solitonic, 65³ | 81.94 | 82.02 | 0.999, met | 17.0 s, 17.0 s |
| solitonic, 129³ | 73.09 | 73.09 | 1.000, met | 17.1 s, 17.6 s |
| Proca, 65³ | 132.26 | 131.56 | 1.005, against the same text: decides nothing | 16.7 s, 16.6 s |
| Proca, 129³ | 128.64 | 127.67 | 1.008, against the same text: decides nothing | 16.8 s, 17.2 s |

0 of 184 million values differ between built-in model and copy. `point_functions_give` (E1): 0 differ for the five models: one card, slabs, and blocks on one card. Blocks on 2 and 4 cards were skipped there: runs on several
AMD cards are not available, so they are tested on the emulated card and on NVIDIA cards only.

RX 9070 XT, commit 8ba88424 (after the join), 28 December. The built-in Proca field uses its kernels by hand; this is the measurement of Proca that counts:

| | built in, ns a point and step | copy | copy / built in, as fast (criterion 0.98) | first step, built in and copy |
|---|---|---|---|---|
| solitonic, 65³ | 81.68 | 81.67 | 1.000, met | 17.2 s, 17.1 s |
| solitonic, 129³ | 73.06 | 73.17 | 0.999, met | 17.3 s, 17.3 s |
| Proca, 65³ | 116.64 | 131.58 | **0.886, missed** | 14.2 s, 16.8 s |
| Proca, 129³ | 108.46 | 127.63 | **0.850, missed** | 14.8 s, 17.0 s |

0 of 184 million values differ. So on this card E4 is met by the model with 10 fields and missed by the one with 22. The RTX 4090 was not measured then. The decision is the Author's, and nothing is changed before it.

**The alternative, from a measurement that exists** (`rebuild_equations_others.md`, first text of Proca; no new run): with an extension model's equations in one text with the spacetime's, whatever its number of fields, the built-in Proca field took 103.03 and 94.93 ns
a point and step on the RX 9070 XT, 1.135 and 1.144 times as fast as the kernels by hand, but its first step took 30.2 and 29.2 s instead of 14.4 and 14.6. That was the built-in field's list, not the copy's; the copy does the same physics in one list too, so about the same was expected; it is measured below.
The compilation is paid at the first step of each run for which the card's driver has not kept the kernels.

RX 9070 XT, the alternative with the copy itself, 28 December, after the miss was known: commit 8ba88424 with one change, the limit in `Written::apart_on_cards` raised, so that every extension model stands in one text with the spacetime's equations:

| | built in, ns a point and step | copy | copy / built in, as fast (criterion 0.98) | first step, built in and copy |
|---|---|---|---|---|
| solitonic, 65³ | 81.790 | 81.849 | 0.999 | 17.09 s, 17.06 s |
| solitonic, 129³ | 73.101 | 73.116 | 1.000 | 17.35 s, 17.46 s |
| Proca, 65³ | 116.561 | 102.704 | 1.135 | 14.37 s, 29.52 s |
| Proca, 129³ | 108.493 | 94.711 | 1.146 | 14.53 s, 29.14 s |

0 of 184 million values differ. With this change the criterion would be met by both models on this card; the first step of the model with 22 fields is about 13 s longer than with a text of its own. The same pair on the RTX 4090 follows.

RTX 4090, commit 8ba88424, 28 December, as it is (a text of its own for an extension model with more than 10 fields):

| | built in, ns a point and step | copy | copy / built in, as fast (criterion 0.98) | first step, built in and copy |
|---|---|---|---|---|
| solitonic, 65³ | 55.052 | 55.087 | 0.999, met | 8.70 s, 8.20 s |
| solitonic, 129³ | 59.974 | 60.207 | 0.996, met | 9.09 s, 9.07 s |
| Proca, 65³ | 75.052 | 81.881 | **0.917, missed** | 16.47 s, 12.07 s |
| Proca, 129³ | 78.611 | 89.777 | **0.876, missed** | 17.80 s, 13.08 s |

RTX 4090, the same commit with the limit raised (every extension model in one text):

| | built in, ns a point and step | copy | copy / built in, as fast (criterion 0.98) | first step, built in and copy |
|---|---|---|---|---|
| solitonic, 65³ | 55.096 | 55.092 | 1.000, met | 9.14 s, 11.28 s |
| solitonic, 129³ | 60.039 | 60.256 | 0.996, met | 10.91 s, 9.56 s |
| Proca, 65³ | 74.248 | 97.765 | **0.759, missed** | 17.59 s, 15.58 s |
| Proca, 129³ | 79.093 | 112.225 | **0.705, missed** | 19.23 s, 16.44 s |

0 values differ in both. So the two cards ask for opposite forms: one text makes the copy of Proca's field faster than the kernels by hand on the RX 9070 XT and slower still on the RTX 4090. There it misses the criterion in both forms, by the least with a text of its own (a step takes 9 to 14 % longer than by hand).
The solitonic field is met on both cards against the built-in model as printed. The Author decides.

**Decided by the Author on 28 December, 08:13:** a model with more than 10 fields has a text of its own on NVIDIA cards and one text with the spacetime's on AMD cards; the miss on the RTX 4090 (8 to 12 % slower than by hand) stays on record. E4 is so met by Proca on the RX 9070 XT, from the
measurement with the limit raised, and missed on the RTX 4090. On the emulated card both forms give the processor's bits for all models of E1 and E2. Joined in commit acb18e67.

**When the built-in complex scalar field goes by hand too** (written on 28 December, before it is measured against the copy). After the RTX 4090's measurement of the built-in models, only Maxwell's equations and the models of extensions stay printed on cards. The ratio of the solitonic field then
compares the copy with kernels by hand, and `point_functions_speed` says in each line which form the built-in model has.

- *The criterion is not read anew.* It asks for 0.98 of the built-in model, and that is the model as the release has it. The measurements above, with both printed, answer another question: an extension's list costs nothing beside a built-in model's list.
- *What is to be expected*, from `matter_speed` with the built-in field printed and by hand: RX 9070 XT 1.10 and 1.13, met; RTX 4090 1.045 at 65³ and 0.943 at 129³, so at 129³ **missed**. It is entered as such if the copy's own measurement says so.

RX 9070 XT, commit d06e3426, 28 December: the built-in models by hand, the extension models in one text, as agreed:

| | built in, by hand, ns a point and step | copy | copy / built in, as fast (criterion 0.98) | first step, built in and copy |
|---|---|---|---|---|
| solitonic, 65³ | 90.049 | 81.656 | 1.103, met | 13.82 s, 16.91 s |
| solitonic, 129³ | 82.508 | 73.073 | 1.129, met | 13.83 s, 17.17 s |
| Proca, 65³ | 116.737 | 102.814 | 1.135, met | 14.06 s, 28.75 s |
| Proca, 129³ | 108.584 | 94.992 | 1.143, met | 14.76 s, 29.01 s |

0 of 184 million values differ, and `point_functions_give` passes there at the same commit. So E4 is met on this card by both models against the kernels by hand. The RTX 4090 is not measured at this commit yet.
