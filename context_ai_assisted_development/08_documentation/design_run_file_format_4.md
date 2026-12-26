# Run-file format 4: the design

26 December 2026, branch `plan/run-file-format-4`. **A proposal on paper: no code and no run file was changed.** Nothing here is decided until the Author says so.

It belongs to step 1 of `plan_rebuild_0.17.md` (D118, D119) and starts from the table for format 4 in `plan_stable_interface.md`, section 2.2 (D65).
IDs such as RUNL-7 are those of the review of 25 December (branch `review/rewrite-2026-12-25`).

**In short**

- Most of format 3 is good and stays: TOML, one block per subject, `[[observe]]`, the coarsest spacing with `points` and `levels`, refusal of keys without effect.
- Three lines come first in every file: the format, the version whose defaults it uses, and the physical system.
- Levels are counted in one way: 1 is the coarsest, everywhere.
- What belongs together stands together: the equation of state, the outer edge and the gauge each get one block.
- A default can change in a later version without changing old files.
- Four questions for the Author are in section 8.

**Where the counts come from.** I read all run files that git holds on this branch: 177 in `verification/` (148), `benchmarks/` (25) and `research/` (4), and 28 small test
files in `solver/src/run/runfile/every_key/`. Together 205. The task spoke of 174; I count 177 here. "Of 177" below always means these.

## 1. What is wrong with format 3

**1. Levels are counted in two ways.** `levels` and an observer's `level` start at 1. `[grid.chains] from`, `follow_from` and `[grid.adaptive] from` start at 0.
In `verification/frontier-bns/runs/bns_apr_0000_coarse.toml` stands `from = 7`, and the comment must explain: "level 8 (the finest) holds one box per star; level 7 is the common region".
Further down, `level = 7` means the common region. 55 of 177 files use both ways. I found no run that went wrong by it. The guide's paragraph "Counting levels" does not mention `from`.

**2. The file does not say which physics it runs.** The program guesses it from `[initial_data] kind`, or from `formulation = "sgb"`. Behind that guess are three readers with
different rules. Example: `benchmarks/runs/sgb/er2021_fig2_a0_h010.toml`.
*Harm:* a Courant factor of −0.25 passed the second and third reader and the run was "completed" (repaired in 0.14). One reader still accepts an excised sphere outside the horizon (GSC-2).
Finished runs of these two systems are computed again at every start (RUNL-3).

**3. Defaults decide the physics and cannot be seen.** `verification/orbiting-binary/runs/binary_r1.toml` names no solver, no `eta`, no `kappa1`, no `courant` and no `dissipation`.
*Harm:* the default solver gave data whose mass is wrong by up to 0.6 % (IDA-1). To repair the default, 19 finished files must now be given the old value by hand (D120).
The default of `a_outer` makes a false magnetic field (MAG-1); one star stopped at t = 306 (changelog).

**4. Some defaults are lengths or times.** `every = 1.0`, `r0 = 1.0` and `eta = 2.0` fit a mass near 1 and nothing else. The merger file above needs `eta = 0.2`.
Only 69 of 177 files give `eta`. No file relies on `every`, and only 5 leave `r0` out, all of a kind that does not take it.

**5. One word, several meanings.** `spin` is an angular momentum with three components (`punctures`), a length (`kerr_schild`) and a number without unit (`fuka_hole`, in
`verification/fuka-hole/runs/coarse.toml`). `mass` is the bare mass of a puncture in `binary_r1.toml` (0.483, while the hole has 0.505), and the true mass elsewhere.
`every` is a time for an observer and a number of steps in `[grid.adaptive]`.

**6. One subject, several places.** The gas law is in `[initial_data] gamma`, `[fluid] eos`, `[fluid] gamma_th` or `[fluid.eos]`. The outer edge is in `[grid] boundary`,
`[evolution] outer_edge`, `[fluid] a_outer` and `[cosmology] exterior`.
*Harm:* star runs with `boundary = "periodic"` used the open edge without a word (repaired in 0.14).

**7. Some wrong values and useless keys pass.** `kappa1 = -1` turns damping into growth and the run "completes" (RUNL-7). `kappa2` with `kappa1 = 0` does nothing and is accepted (RUNL-8).
In the eight files of `verification/stationary-trumpet/`, `[gauge] initial` would have no effect; only a comment in the extension's source says so.
*The cause:* the keys are listed by hand in many places (RUNL-17). One new option, `outer_edge`, touched 28 files.

**8. Paths depend on the folder in which one stands.** Three habits exist: `../data/…` (`verification/fuka-hole`), `data/…` (`verification/frontier-bns`) and
`verification/neutron-star-merger/data/…`. 38 of 177 files name such a path.
*Harm:* when the data of five merger files moved to another folder, their checkpoints could not be continued (changelog, 0.13).

**9. Small rules are broken.** The observer is `constraint` for scalar-Gauss-Bonnet gravity and `constraints` elsewhere. There, damping is `kappa = -1.0`; elsewhere it is positive.
Values are written `"from-data"` and `"keep_density"`. `follow` is a number, a word, or true.
The two horizon searches of `binary_r1.toml` are written as `horizon_2` and `horizon_3`, by their place in the list. One more observer above them renames both. 38 of 177 files have two observers of one kind.

**10. Extensions share all names with the program.** When `[checkpoint]` became a table of the program, an extension's table of that name was refused from then on (changelog).
`verification/stationary-trumpet/runs/medium.toml` carries the comment "Read by gpu/examples/stationary_trumpet.rs, not by `roemer`", because the file itself cannot say it.

## 2. The principles

1. **The file says what is computed.** System, equations, state, numerics, measurements and computer have separate blocks.
2. **One word means one thing, and one thing has one place.**
3. **A default is a method or a pure number.** Lengths, times and masses are given by the user or derived from the data.
4. **Same file, same choices, later too.** If the program cannot keep that, it says so.
5. **Nothing is ignored.** A key that is wrong, unknown or without effect is refused by name.
6. **A block switches its subject on.** There is no extra key `true`.
7. **Every key is one row in one table.** Reader, checks, guide and conversion come from it (RW-10).

## 3. Old and new, five real files

The old files are shown without their comments. I made the new ones with a throw-away script that follows section 5, and compared them with it (section 5, last part).
They say `defaults = "0.16"` because they are converted files of finished runs; section 4.3 explains it. A new file says `"0.17"`.

### 3.1 A black-hole binary

`verification/orbiting-binary/runs/binary_r1.toml`, old:

```toml
format = 3
[grid]
spacing = 2.0
points = 81
levels = 7
[grid.chains]
from = 4
points = 45
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
mass = 0.483
position = [3.257, 0.0, 0.0]
momentum = [0.0, 0.133, 0.0]
[[initial_data.puncture]]
mass = 0.483
position = [-3.257, 0.0, 0.0]
momentum = [0.0, -0.133, 0.0]
[gauge]
initial = "pre-collapsed"
[evolution]
t_end = 250.0
[device]
kind = "gpu"
[[observe]]
kind = "track"
every = 1.0
[[observe]]
kind = "horizon"
every = 2.0
puncture = 1
level = 6
r0 = 0.3
[[observe]]
kind = "horizon"
every = 2.0
level = 5
r0 = 1.0
l_max = 8
[[observe]]
kind = "waves"
every = 1.0
radii = [30.0, 40.0, 50.0]
l_max = 4
[[observe]]
kind = "constraints"
every = 10.0
level = 4
r_in = 5.0
r_out = 8.0
```

New:

```toml
format = 4
defaults = "0.16"
system = "vacuum"

[grid]
spacing = 2.0            # of level 1, the coarsest
points = 81
levels = 7
[grid.chains]
first_level = 5          # levels 5 to 7: one box per hole
points = 45

[initial_data]
kind = "punctures"
solver = "finite_difference"   # as this run was made (D120)
[[initial_data.puncture]]
bare_mass = 0.483
position = [3.257, 0.0, 0.0]
momentum = [0.0, 0.133, 0.0]
[[initial_data.puncture]]
bare_mass = 0.483
position = [-3.257, 0.0, 0.0]
momentum = [0.0, -0.133, 0.0]

[gauge]
initial = "pre_collapsed"
eta = 2.0                # was hidden
[evolution]
t_end = 250.0
[evolution.damping]
kappa1 = 0.02            # was hidden

[device]
kind = "gpu"

[[observe]]
kind = "track"
every = 1.0
[[observe]]
kind = "horizon"
name = "horizon_2"       # the name in the old output
every = 2.0
body = 1
level = 6
r0 = 0.3
[[observe]]
kind = "horizon"
name = "horizon_3"
every = 2.0
body = "common"          # was meant by leaving `puncture` out
level = 5
r0 = 1.0
l_max = 8
[[observe]]
kind = "waves"
every = 1.0
radii = [30.0, 40.0, 50.0]
l_max = 4
[[observe]]
kind = "constraints"
every = 10.0
level = 4
r_in = 5.0
r_out = 8.0
```

The line `solver` is not in the old file on this branch yet. D120 adds it there for 0.16.

### 3.2 Two neutron stars, with a table, a magnetic field and neutrinos

`verification/frontier-bns/runs/bns_apr_0000_coarse.toml`, old:

```toml
format = 3
[grid]
spacing = 32.0
points = 65
levels = 8
[grid.chains]
from = 7
common_points = 105
points = 69
[initial_data]
kind = "fuka"
file = "data/fuka_apr_0000_coarse.values"
eos_tolerance = 0.01
[[initial_data.star_centre]]
position = [-15.237452, 0.0, 0.0]
[[initial_data.star_centre]]
position = [15.237452, 0.0, 0.0]
[gauge]
initial = "from-data"
eta = 0.2
[evolution]
dissipation = 0.5
t_end = 9800.0
[evolution.damping]
kappa1 = 0.02
kappa2 = 0.0
[device]
kind = "gpu"
[fluid]
reconstruction = "ppm"
riemann = "hlle"
excision_lapse = 0.2
mhd = true
e_mag = 1.399e-5
n_s = 2
p_cut = 0.4
[fluid.eos]
kind = "tabulated"
table = "data/APRLDP_3335_rho420_temp167_ye66_gitf0fc21f_20261218.h5"
cold_temperature = 0.01
atm_temperature = 0.01
[fluid.atmosphere]
rho_atm = 9.99e-14
profile = { r0 = 50.11, power = 6.0 }
rho_floor = "table"
temperature_power = 0.4
[neutrinos]
scheme = "m1"
closure = "minerbo"
[[observe]]
kind = "track"
every = 8.0
[[observe]]
kind = "fluid"
every = 8.0
[[observe]]
kind = "magnetic"
every = 8.0
[[observe]]
kind = "neutrinos"
every = 8.0
radii = [100.0, 501.1]
[[observe]]
kind = "waves"
every = 8.0
radii = [100.0, 150.0, 200.0, 300.0]
l_max = 4
[[observe]]
kind = "constraints"
every = 48.0
level = 7
[[observe]]
kind = "horizon"
every = 96.0
r0 = 2.0
[[observe]]
kind = "tracers"
every = 24.0
count = 10000
unbound = "bernoulli"
[[observe]]
kind = "fields"
every = 48.0
fields = ["rho", "b2"]
plane = "xy"
[[observe]]
kind = "fields"
every = 48.0
fields = ["rho", "b2"]
plane = "xz"
```

New:

```toml
format = 4
defaults = "0.16"
system = "fluid"

[grid]
spacing = 32.0
points = 65
levels = 8
[grid.chains]
first_level = 8          # level 8: one box per star; level 7: the common region
points = 69
common_points = 105

[initial_data]
kind = "fuka"
file = "../data/fuka_apr_0000_coarse.values"   # from this file's folder
eos_tolerance = 0.01
[[initial_data.star_centre]]
position = [-15.237452, 0.0, 0.0]
[[initial_data.star_centre]]
position = [15.237452, 0.0, 0.0]

[fluid]
reconstruction = "ppm"
riemann = "hlle"
excision_lapse = 0.2
[fluid.eos]
kind = "tabulated"
table = "../data/APRLDP_3335_rho420_temp167_ye66_gitf0fc21f_20261218.h5"
cold_temperature_mev = 0.01
atm_temperature_mev = 0.01
[fluid.atmosphere]
rho_atm = 9.99e-14
profile = { r0 = 50.11, power = 6.0 }
rho_floor = "table"
temperature_power = 0.4
[fluid.magnetic]         # this block switches the field on
e_mag = 1.399e-5
n_s = 2
p_cut = 0.4

[neutrinos]
scheme = "m1"
closure = "minerbo"

[gauge]
initial = "from_data"
eta = 0.2
[evolution]
t_end = 9800.0
dissipation = 0.5
[evolution.damping]
kappa1 = 0.02
kappa2 = 0.0

[device]
kind = "gpu"

[[observe]]
kind = "track"
every = 8.0
[[observe]]
kind = "fluid"
every = 8.0
[[observe]]
kind = "magnetic"
every = 8.0
[[observe]]
kind = "neutrinos"
every = 8.0
radii = [100.0, 501.1]
[[observe]]
kind = "waves"
every = 8.0
radii = [100.0, 150.0, 200.0, 300.0]
l_max = 4
[[observe]]
kind = "constraints"
every = 48.0
level = 7                # the common region, as in first_level - 1
[[observe]]
kind = "horizon"
every = 96.0
r0 = 2.0
[[observe]]
kind = "tracers"
every = 24.0
count = 10000
unbound = "bernoulli"
[[observe]]
kind = "fields"
name = "fields_9"
every = 48.0
fields = ["rho", "b2"]
plane = "xy"
[[observe]]
kind = "fields"
name = "fields_10"
every = 48.0
fields = ["rho", "b2"]
plane = "xz"
```

### 3.3 Cosmology

`verification/blind-cosmology/runs/sigw_n256_a1e-2.toml`, old:

```toml
format = 3
[grid]
points = 256
spacing = 0.02454369260617026
boundary = "periodic"
[initial_data]
kind = "curvature_perturbation"
a_zeta = 1e-2
sigma = 0.05
k_star = 20.0
h0 = 100.0
seed = 1
[cosmology]
mu_l = 4.0
hubble_courant = 0.01
[evolution]
t_end = 6.283185307179586
courant = 0.25
dissipation = 0.0
formulation = "bssn"
[device]
kind = "gpu"
[[observe]]
kind = "gw_spectrum"
every = 0.6283185307179586
[[observe]]
kind = "flrw"
every = 0.06283185307179586
[[observe]]
kind = "constraints"
every = 0.3141592653589793
```

New:

```toml
format = 4
defaults = "0.16"
system = "cosmology"     # a universe filled with radiation

[grid]
points = 256
spacing = 0.02454369260617026
[boundary]
kind = "periodic"

[initial_data]
kind = "curvature_perturbation"
a_zeta = 1e-2
sigma = 0.05
k_star = 20.0
h0 = 100.0
seed = 1

[gauge]
mu_l = 4.0               # the block [cosmology] is no longer needed
[evolution]
formulation = "bssn"
t_end = 6.283185307179586
courant = 0.25
hubble_courant = 0.01    # the other limit on the time step
dissipation = 0.0

[device]
kind = "gpu"

[[observe]]
kind = "gw_spectrum"
every = 0.6283185307179586
[[observe]]
kind = "flrw"
every = 0.06283185307179586
[[observe]]
kind = "constraints"
every = 0.3141592653589793
```

### 3.4 Scalar-Gauss-Bonnet gravity

`benchmarks/runs/sgb/er2021_fig2_a0_h010.toml`, old:

```toml
format = 3
[grid]
spacing = 3.2
points = 65
levels = 6
[initial_data]
kind = "kerr_schild"
mass = 1.0
spin = 0.0
[evolution]
formulation = "sgb"
t_end = 100.0
dissipation = 0.5
[evolution.sgb]
lambda = 0.07
a_tilde = 0.2
a_hat = 0.4
kappa = -1.0
shift_term = true
[excision]
radius = 1.1
switch_off = [1.5, 1.9]
[device]
kind = "gpu"
[[observe]]
kind = "horizon"
every = 1.6
[[observe]]
kind = "constraint"
every = 1.6
```

New:

```toml
format = 4
defaults = "0.16"
system = "scalar_gauss_bonnet"

[grid]
spacing = 3.2
points = 65
levels = 6

[scalar_gauss_bonnet]    # the theory
lambda = 0.07
switch_off = [1.5, 1.9]  # the coupling falls to 0 between these radii

[initial_data]
kind = "kerr_schild"
mass = 1.0
kerr_a = 0.0             # the length a, not an angular momentum

[gauge]
a_tilde = 0.2
a_hat = 0.4
[evolution]
t_end = 100.0
dissipation = 0.5
shift_term = true
[evolution.damping]
kappa = 1.0              # positive damps, as everywhere
[[excision]]             # one block per hole
body = 1
radius = 1.1

[device]
kind = "gpu"

[[observe]]
kind = "horizon"
every = 1.6
[[observe]]
kind = "constraints"
name = "constraint"      # the name in the old output
every = 1.6
```

The repository has no real generalized harmonic file, only four test files. In format 4 such a file has `system = "vacuum"` and `formulation = "gh"`.

### 3.5 A run with an extension

`verification/stationary-trumpet/runs/medium.toml`, old:

```toml
format = 3
[grid]
spacing = 4.0
points = 97
levels = 8
[initial_data]
kind = "stationary_trumpet"
mass = 1.0
coordinates = "driver"
position = [0.015625, 0.015625, 0.015625]
[gauge]
eta = 1.0
[evolution]
t_end = 50.0
[device]
kind = "gpu"
[[observe]]
kind = "fields"
every = 10.0
plane = "xy"
levels = "all"
fields = ["alpha", "chi", "K", "beta", "gt_xx", "gt_xy", "gt_xz", "gt_yy", "gt_yz", "gt_zz"]
```

New:

```toml
format = 4
defaults = "0.16"
system = "vacuum"

[grid]
spacing = 4.0
points = 97
levels = 8

[initial_data]
kind = "stationary_trumpet:hole"   # the extension, a colon, its kind
mass = 1.0
coordinates = "driver"
position = [0.015625, 0.015625, 0.015625]

[gauge]
eta = 1.0
[evolution]
t_end = 50.0
[evolution.damping]
kappa1 = 0.02            # was hidden

[device]
kind = "gpu"

[[observe]]
kind = "fields"
every = 10.0
plane = "xy"
levels = "all"
fields = ["alpha", "chi", "K", "beta", "gt_xx", "gt_xy", "gt_xz", "gt_yy", "gt_yz", "gt_zz"]
```

A program without this extension now says: "this file needs the extension `stationary_trumpet`, which this program does not have".

An extension with a table of its own, from the guide's chapter on extensions (`[light]`, the kind `toroidal_pulse`, the observer `div_e`), becomes `[extension.my_light]`,
`kind = "my_light:toroidal_pulse"` and `kind = "my_light:div_e"`.

## 4. The rules in full

### 4.1 The first three lines

| Key | Meaning |
|---|---|
| `format` | 4. How the file is spelled |
| `defaults` | A version such as `"0.17"`. Which defaults the file uses (4.3) |
| `system` | Which physics (below) |

All three are required.

| `system` | What is evolved | Kinds of initial data |
|---|---|---|
| `"vacuum"` | gravity alone | `flat`, `punctures`, `xcts` with holes, `fuka_hole`, `kerr_schild`, `gauge_wave`, `linear_wave` |
| `"fluid"` | gravity and a fluid; magnetic field and neutrinos by their blocks | `tov`, `stars`, `xcts` with a star, `lorene`, `fuka` |
| `"complex_scalar"` | gravity and a complex scalar field | `boson_star` |
| `"proca"` | gravity and a massive vector field | `proca_star` |
| `"cosmology"` | a universe of radiation | `curvature_perturbation`, `curvature_bump`, `flrw` |
| `"scalar_gauss_bonnet"` | that theory of gravity | `kerr_schild` |

The system and the kind of data must fit together, or the file is refused. This is a little double on purpose: the reader of a file sees the physics in line three.
The formulation of Einstein's equations (`z4c`, `ccz4`, `z4cc`, `bssn`, `gh`) is not a system. It stays in `[evolution]`. Matter of an extension runs with `system = "vacuum"` and the extension's block.

`z4cc` stays for now, though the review found it equal to `ccz4` in this code (SPT-1).

### 4.2 The blocks

| Block | Question it answers |
|---|---|
| `[grid]`, with `.follow`, `.chains`, `.adaptive` | Where are the points? |
| `[boundary]` | What happens at the outer edge? |
| `[initial_data]` | What is there at the start? |
| `[fluid]`, with `.eos`, `.atmosphere`, `.magnetic`; `[neutrinos]`; `[complex_scalar]`; `[scalar_gauss_bonnet]` | Which matter and which theory? |
| `[gauge]` | How are the coordinates chosen? |
| `[evolution]`, with `.damping`; `[[excision]]` | How is it computed? |
| `[[observe]]` | What is measured? |
| `[extension.NAME]` | What does an extension need? |
| `[device]`, `[checkpoint]` | Where is it computed, and what is kept? Never changes a result |

One rule follows: `[initial_data]` holds only the state at t = 0. The potential of the scalar field, the damping of the Proca field and the exponent of the gas law act all the time, so they move out.

**Names and values.**
- Names and values are small letters with underscores. The only exception is `"1+log"`, which is the condition's name.
- Each key has one type. A few numbers also accept one fixed word, and the guide lists it: `rho_floor = "table"`, `body = "common"`, `levels = "all"`, `gpus = "all"`.
- `15.0` is not a whole number. `1` is accepted where `1.0` is meant.
- A number of steps ends in `_steps`. Everything else that is called `every` is a time.
- Where zero makes no sense as a value it means "off", as today: `w_max`, `excision_lapse`, `fast_below_lapse`, `max_box`.

**Units.**
- G = c = 1. The unit of length is the user's own, as today.
- With a table or a named equation of state the unit of mass is the Sun's, because the numbers inside are fixed. `roemer check` says which case holds.
- A key in any other unit has it in its name: `cold_temperature_mev`, `memory_budget_gb`, `launch_us`.
- Densities and energies stay in code units. The guide gives the factors. I propose no arithmetic with units: nobody has asked for it.

**Paths** count from the folder of the run file. A text given from Python has no folder; there they count from the working folder.

### 4.3 Defaults

A key may have a default in three cases:
- it is a method or a pure number: `courant = 0.25`, `reconstruction = "mc"`;
- it is derived from the data or the grid: the shell of `constraints`, `kappa = 1/mass`;
- the system fixes the unit: `dr` of a boson star, whose field has mass 1.

Otherwise it is required. New among the required keys: `every`, `position` of every body that takes one, `seed`, `rho_atm`, `[fluid.eos]`, `k` with a gas law, and `r0` for a hole that is not excised.
`eta` and `kappa1` are lengths too; they are question 2. The five examples show them as required.

Two defaults may depend on the system, and the guide shows both: `dissipation` is 0.1, and 0.5 for scalar-Gauss-Bonnet gravity. `[boundary] kind` is described in 4.5.

**When a default changes.** A file names the version whose defaults it uses. The table of keys keeps every default with the version from which it holds:

| Key | from 0.16 | from 0.19 (invented example) |
|---|---|---|
| `[fluid.magnetic] outer_boundary` | `"extrapolate"` | `"gradient"` |

1. A file with `defaults = "0.17"` keeps `"extrapolate"` in every later version. `roemer check` adds: "since 0.19 the default is gradient".
2. A key that is added later has a row "before: the old behaviour". So old files keep it.
3. If the program no longer has the old choice, the file is refused. The message names the key and the last version that had it.
4. A file with a version newer than the program is refused.
5. To take the new defaults, the user changes one line. `roemer check` then lists what changes.

**What this cannot do.** A repaired fault changes numbers without any key. For this the program has a short list: version, systems and keys concerned, one sentence.
`roemer check`, and the run in its log, print the entries that are newer than `defaults` and concern this file. So the file gives the same choices, and says where the numbers will differ. It does not promise the same digits.

**The full file.** `roemer check --full FILE` prints the file with every default written out. The output stores that text beside the user's own. So a result can be read without knowing the program's history.

This differs from the sentence in `plan_stable_interface.md`, "one set of defaults". That was meant against two sets for two formats. The defaults here depend on the version named, not on the format's number.

### 4.4 The grid: levels and boxes

- `spacing` is that of level 1, the coarsest. Each further level has half of it. `roemer check` prints the finest.
- **Level 1 is the coarsest, `levels` is the finest, everywhere.** Reason: one more fine level then renames nothing, and the outer edge is always level 1.
- `from` becomes `first_level`, so a number from an old file cannot slip through with a new meaning.

There are four ways to place the refined boxes. `[grid.follow]` cannot stand with one of the other two blocks:

| Written | Boxes |
|---|---|
| no block | all about `centre`, at rest |
| `[grid.follow]` | one box per level, moving with `body = 1` or `"mean"` |
| `[grid.chains]` | from `first_level` on one box per body; they merge when they meet |
| `[grid.adaptive]` | laid out anew from a criterion; may start from the chains |

- `first_level` is at least 2, since level 1 never moves. Default 2 for `follow`; required for `chains`; for `adaptive` that of the chains, else 2.
- `common_points` is the size of level `first_level − 1`, and needs `first_level` of 3 or more.
- `points` is 4k + 1 as soon as there are refined levels, as today.
- `body` counts the bodies in the order of the file, from 1.

`[grid.chains]` keeps its name. 75 of 177 files use it, and none of them uses `follow`.

### 4.5 The outer edge

`[boundary] kind` takes the place of three keys.

| Value | Meaning | Today |
|---|---|---|
| `"interior_rate"` | outgoing waves, plus the interior's own rate of change; the default | `"radiative"` |
| `"sommerfeld"` | outgoing waves alone | `"radiative"` with `outer_edge = "sommerfeld"`; and `"radiative"` of the generalized harmonic system |
| `"fixed"` | keeps its first values; generalized harmonic only | `"fixed"` |
| `"periodic"` | repeats | `"periodic"` |
| `"flrw"` | the outer three layers follow the homogeneous universe; cosmology only | `"periodic"` with `[cosmology] exterior = "flrw"` |

The word `"radiative"` goes, because it stands for two different rules today. The generalized harmonic and scalar-Gauss-Bonnet systems keep their present rule, `"sommerfeld"`, as default until the repair of GSC-1 (D116) says otherwise.
Cosmology has no default here, because today's reader asks for the key too. The edge of the vector potential stays with the magnetic field, as `outer_boundary`.

### 4.6 Matter, gauge, evolution, excision

**`[fluid.eos]`** is required for a fluid and is the only place of the gas law:

| `kind` | Keys |
|---|---|
| `"gamma_law"` | `gamma` |
| `"piecewise"` | `name` (`"sly"`, `"apr4"`, …), or `k0`, `gammas`, `densities`; `gamma_th` (1.75) |
| `"tabulated"` | `table`, `cold_temperature_mev` (0.01), `atm_temperature_mev` (0.01), `atm_ye` |
| `"from_data"` | none; for `lorene`, whose data bring their own |

`k` stays with the star in `[initial_data]`. It sets the star's pressure at the start; a gas law evolves only `gamma`.

**`[gauge]`** holds the coordinates for every system: `lapse`, `shift`, `eta`, `initial`; for `gh` also `source`, `mu_l`, `mu_s`, `exponent`; for scalar-Gauss-Bonnet `a_tilde`, `a_hat`; for cosmology `mu_l`.
`initial = "from_data"` is the default of data that bring their lapse and shift. Extensions declare whether theirs do.

**`[evolution.damping]`** holds every damping, and positive always damps: `kappa1`, `kappa2`, `divide_by_lapse` (Z4 family), `gamma0` (`gh`), `kappa` (scalar-Gauss-Bonnet), `gauss` (Proca).

**`[[excision]]`** is one block per hole, with `body`. Today only one hole can be excised, so more than one block is refused. The list is there because two holes need it, and a later change from table to list would break files.

**Options on trial.** `join_order`, `ricci_gamma`, `impose_algebraic_constraints`, `dissipation_weight`, `dissipation_shift_weight` and the choices of the outer edge may become the code or go away (D88).
They stay where they are. If one goes, a file that names the choice which the program then always takes is read with a note. Any other value is refused with the reason and the last version.

### 4.7 What is refused

Before the run, by name, with the nearest known word; all errors at once, not only the first:
1. an unknown block, key, kind or value;
2. a missing required key;
3. a wrong type, a number that is not finite, a value outside the range in the table of keys;
4. a key without effect in this file. The condition stands in the key's row, so it cannot be forgotten;
5. keys that contradict each other: two amplitudes of one field, a system and a kind that do not fit;
6. geometry that cannot work: a sphere near a box's face, an excised sphere outside the horizon, a level that does not exist, two bodies in one place;
7. two observers with one name;
8. a file of format 3 or older. The message names the command of section 6.

A negative damping is refused. A default that is written out is accepted wherever the key has an effect.

**Checking without the data.** `roemer check` must read a file whose table or values file is not on this computer. It then says "not here, not checked". Today the reader opens the table while it reads the file. `roemer run` needs the data.

### 4.8 Observers and output

- `kind` and `every` are required. `name` is the name of the series in the output. Without it the name is the kind.
- Two observers of one kind both need a `name`. So adding one never renames another.
- The k-th output is due at t₀ + k × `every`, not at a sum that collects rounding errors (RUNL-5).
- For two or more holes `horizon` needs `body`: a number, or `"common"` for the surface round all of them.
- Otherwise the observers and their keys stay. Their defaults of 48 rings (D111, D113, D114) stay too.
- The output stores the user's text, the full text, the version, and the size and SHA-256 of every input file. A finished run is then skipped only if its inputs are the same too (RUNL-12).

### 4.9 Devices and several cards

- `[device]` stays: `kind`, `gpus`, `computers`, `block_points`, `memory_budget_gb`.
- `gpus` is a number, `"all"`, or a list such as `[0, 1]`.
- `ram_expansion` is true or false. Today it is `"auto"` or false.
- Measured numbers of cards: `[device.machine]` in the file, or `machine_file` for a file. Today one key does both.
- The options `--gpus` and `--computers` of the command stay stronger than the file. So a published file needs no address in it.
- The results do not depend on this block. A checkpoint continues on any device.

### 4.10 Checkpoints, restart, branches

- `[checkpoint]`: `keep_last` as today, for every system; new `minutes` (15), as planned in D65's table. Today it is always 15, or 30 for generalized harmonic and scalar-Gauss-Bonnet runs.
- The same command continues a run. This needs the same values after all defaults are filled in. Comments, order and written-out defaults do not matter. `[device]` and `[checkpoint]` never matter.
- Input files are compared by content, not by path.
- `roemer run --from CHECKPOINT` stays the way to branch and to go on to a later `t_end`. It stays a command and gets no key, because it says where a run starts, not what it is. The output records it.
- A refusal names the key that differs and the command that works (RUNL-13).
- Start, continue and branch are one function for all systems.
- Checkpoints of 0.16 and older cannot be continued in 0.17 (D118: 1.0 reads those of 0.17 and later).

### 4.11 Random numbers

Only `curvature_perturbation` draws random numbers. Its `seed` becomes required; all 12 files give it already. Tracers are placed without chance. Any later piece that uses chance must have a required `seed` in its own block.

### 4.12 Extensions

- A kind of initial data or an observer is written `extension:piece`. A name without a colon always belongs to the program.
- The extension's table is `[extension.NAME]`. If it has several, they are tables inside it.
- `NAME` has underscores. `stationary-trumpet` becomes `stationary_trumpet`.
- Its keys go through the same table: type, range, default, condition. Keys inside nested tables too; today an unknown one can pass.
- An extension must also name the files it reads, so that their content is checked.
- The program can then never take a name away from an extension, nor the other way round.

### 4.13 Looked at and kept

`spacing` as the coarsest one (every file is written so), `kappa1`, `eta` and other letters known from papers, `cowling`, flat `dissipation` keys, `tov` for one star and `stars` for several, `star_centre` for imported stars,
the keys of `[fluid.atmosphere]`, `[neutrinos]` and `[grid.adaptive]`, and `[device]` inside the run file (152 of 177 files ask for the card).

## 5. Every key of format 3

How to read it: the heading is the old block. "Stays" means same block, same name, same meaning. A place such as `[gauge] source` is the new one. **R** means required in format 4.

**Top of the file**

| Format 3 | Format 4 | Remark |
|---|---|---|
| `format` | stays | 4; beside it, new and **R**: `defaults`, `system` |
| `grid`, `initial_data`, `gauge`, `evolution`, `fluid`, `neutrinos`, `device`, `checkpoint`, `observe` | stays | blocks |
| `excision` | `[[excision]]` | a list, one per hole, new key `body` **R** |
| `cosmology` | gone | its three keys have better places |

**`[grid]`**

| Format 3 | Format 4 | Remark |
|---|---|---|
| `spacing`, `points`, `levels`, `centre` | stays | `levels` 1, `centre` the origin; `spacing` and `points` **R** |
| `boundary` | `[boundary] kind` | values in 4.5 |
| `follow` | `[grid.follow] body` | `true` of `gh` becomes 1 |
| `follow_from` | `[grid.follow] first_level` | one more than before; default 2 |
| `chains`, `adaptive` | stays | blocks |

**`[grid.chains]`**

| Format 3 | Format 4 | Remark |
|---|---|---|
| `from` | `[grid.chains] first_level` | one more than before; **R** |
| `points`, `common_points` | stays | default: `[grid] points` |

**`[grid.adaptive]`**

| Format 3 | Format 4 | Remark |
|---|---|---|
| `every` | `[grid.adaptive] every_steps` | steps of level 1; 4 |
| `from` | `[grid.adaptive] first_level` | one more than before |
| `criterion`, `threshold`, `buffer`, `min_box`, `max_box`, `max_boxes`, `efficiency`, `puncture_points` | stays | defaults as today |

**`[initial_data]`**

| Format 3 | Format 4 | Remark |
|---|---|---|
| `kind` | stays | **R**; an extension's kind with its prefix |
| `solver`, `n_a`, `n_b`, `n_phi` | stays | `"finite_difference"` with an underscore; the default is that of 0.16 after D120 |
| `puncture`, `star`, `star_centre` | stays | always lists; the star of `xcts` is a single table today |
| `omega`, `lapse_at_puncture`, `tolerance` | stays | `xcts` |
| `file`, `eos_tolerance` | stays | the path counts from the run file |
| `horizon_radius`, `filling_order` | stays | `fuka_hole` |
| `mass`, `position`, `velocity` | stays | `kerr_schild`: `position` **R** with `gh`; `mass` also of `fuka_hole` |
| `spin` | `[initial_data] kerr_a` or `[initial_data] dimensionless_spin` | `kerr_schild`: the length a. `fuka_hole`: the number |
| `amplitude`, `width` | stays | test waves, `curvature_bump` |
| `h0`, `a_zeta`, `sigma`, `k_star`, `seed` | stays | `seed` **R** |
| `rho_c`, `k`, `pressure_factor`, `radial_velocity` | stays | `tov`; `k` **R** with a gas law, today 100 |
| `gamma` | `[fluid.eos] gamma` | the fluid keeps it all the time; **R** there, today 2 |
| `superposition`, `dr` | stays | boson and Proca stars |
| `potential`, `lambda`, `sigma0` | `[complex_scalar] potential`, `[complex_scalar] lambda`, `[complex_scalar] sigma0` | the field's equation, not its start |
| `kappa` | `[evolution.damping] gauss` | Proca; the damping of its Gauss constraint |
| `rho_atm`, `initial_gauge`, `eos`, `gamma_th` | gone | no file can use them: the reader makes these copies for itself |

**`[[initial_data.puncture]]`**

| Format 3 | Format 4 | Remark |
|---|---|---|
| `mass` | `[[initial_data.puncture]] bare_mass` | **R**; it is not the hole's mass |
| `position` | stays | **R** |
| `momentum`, `spin` | stays | zero; `spin` is the angular momentum |

**`[[initial_data.star]]`**

| Format 3 | Format 4 | Remark |
|---|---|---|
| `position` | stays | **R**, except for `xcts`, whose star has none |
| `velocity`, `phase` | stays | zero |
| `rho_c`, `k` | stays | as for `tov` |
| `gamma` | `[fluid.eos] gamma` | only `xcts` has it here |
| `central_amplitude`, `frequency`, `central_potential` | stays | boson star; Proca star, one of the two |
| `dr`, `superposition` | gone | the recorded list puts them here by mistake; they are keys of `[initial_data]` |

**`[[initial_data.star_centre]]`**

| Format 3 | Format 4 | Remark |
|---|---|---|
| `position` | stays | **R** |

**`[gauge]`**

| Format 3 | Format 4 | Remark |
|---|---|---|
| `lapse`, `shift` | stays | `"1+log"`, `"gamma_driver"` |
| `eta` | stays | question 2 |
| `initial` | stays | `"pre_collapsed"`, `"from_data"`; question 3 |

**`[cosmology]`**

| Format 3 | Format 4 | Remark |
|---|---|---|
| `mu_l` | `[gauge] mu_l` | 4 |
| `hubble_courant` | `[evolution] hubble_courant` | 0.01 |
| `exterior` | `[boundary] kind` | `"flrw"` |

**`[evolution]`**

| Format 3 | Format 4 | Remark |
|---|---|---|
| `t_end`, `courant`, `dissipation`, `cowling` | stays | `t_end` **R** |
| `formulation` | stays | `"z4c"`; the value `"sgb"` becomes the system |
| `dissipation_weight`, `ricci_gamma`, `impose_algebraic_constraints`, `join_order` | stays | on trial; values with underscores |
| `dissipation_shift_weight` | stays | a number only; the word `"8/3"` is written 2.6666666666666665, the same bits |
| `outer_edge` | `[boundary] kind` | see 4.5 |
| `damping` | stays | a block |
| `gh`, `sgb` | gone | blocks; their keys have better places |

**`[evolution.damping]`**

| Format 3 | Format 4 | Remark |
|---|---|---|
| `kappa1` | stays | question 2 |
| `kappa2`, `divide_by_lapse` | stays | 0, false |

**`[evolution.gh]`**

| Format 3 | Format 4 | Remark |
|---|---|---|
| `gamma0` | `[evolution.damping] gamma0` | default 1/mass instead of 0 (D65); without a hole **R** |
| `gauge_source` | `[gauge] source` | `"initial"` |
| `mu_l`, `mu_s`, `exponent` | `[gauge] mu_l`, `[gauge] mu_s`, `[gauge] exponent` | 0, 0, 0.5 |
| `shift_term` | `[evolution] shift_term` | default as today |

**`[evolution.sgb]`**

| Format 3 | Format 4 | Remark |
|---|---|---|
| `lambda` | `[scalar_gauss_bonnet] lambda` | **R** |
| `a_tilde`, `a_hat` | `[gauge] a_tilde`, `[gauge] a_hat` | as today |
| `kappa` | `[evolution.damping] kappa` | the sign is turned; 1/mass |
| `shift_term` | `[evolution] shift_term` | true |

**`[excision]`**

| Format 3 | Format 4 | Remark |
|---|---|---|
| `radius`, `scheme`, `from_horizon`, `buffer` | `[[excision]] radius`, `[[excision]] scheme`, `[[excision]] from_horizon`, `[[excision]] buffer` | `radius` **R** |
| `switch_off` | `[scalar_gauss_bonnet] switch_off` | it belongs to the coupling; **R** |

**`[fluid]`**

| Format 3 | Format 4 | Remark |
|---|---|---|
| `reconstruction`, `riemann`, `positivity`, `prolongation`, `excision_lapse` | stays | defaults as today |
| `eos` | `[fluid.eos] kind` or `[fluid.eos] name` | always a block; **R** |
| `gamma_th` | `[fluid.eos] gamma_th` | 1.75 |
| `atmosphere` | stays | a block |
| `mhd` | gone | the block `[fluid.magnetic]` switches the field on |
| `a_b`, `b_max`, `e_mag` | `[fluid.magnetic] a_b`, `[fluid.magnetic] b_max`, `[fluid.magnetic] e_mag` | at most one |
| `p_cut`, `n_s`, `xi`, `w_max`, `p_limits` | `[fluid.magnetic] p_cut`, `[fluid.magnetic] n_s`, `[fluid.magnetic] xi`, `[fluid.magnetic] w_max`, `[fluid.magnetic] p_limits` | defaults as today |
| `a_outer` | `[fluid.magnetic] outer_boundary` | default as in 0.16 |

**`[fluid.eos]`**

| Format 3 | Format 4 | Remark |
|---|---|---|
| `kind` | stays | **R**; two more values, see 4.6 |
| `k0`, `gammas`, `densities`, `table`, `atm_ye` | stays | the path of `table` counts from the run file |
| `cold_temperature`, `atm_temperature` | `[fluid.eos] cold_temperature_mev`, `[fluid.eos] atm_temperature_mev` | 0.01 |

**`[fluid.atmosphere]`**

| Format 3 | Format 4 | Remark |
|---|---|---|
| `rho_atm` | stays | **R**, today 1e-10; all 75 files with this block give it |
| `threshold`, `reset_below`, `cold_below`, `pressure_floor`, `failed_recovery`, `rho_floor`, `temperature_power`, `profile` | stays | defaults as today |

**`[fluid.atmosphere.profile]`**

| Format 3 | Format 4 | Remark |
|---|---|---|
| `r0`, `power` | stays | both **R** in the profile |

**`[neutrinos]`**

| Format 3 | Format 4 | Remark |
|---|---|---|
| `scheme` | stays | **R**; the value `"none"` goes: leave the block out |
| `processes`, `sweeps`, `initial_sweeps`, `initial_tolerance`, `diffusion_factor`, `closure`, `opacity_correction`, `correction_max`, `tolerance`, `iterations`, `initial`, `weak_equilibrium` | stays | defaults as today; the table of keys gets their types, which are "any" today |

**`[device]`**

| Format 3 | Format 4 | Remark |
|---|---|---|
| `kind`, `gpus`, `computers`, `block_points`, `memory_budget_gb` | stays | |
| `ram_expansion` | stays | true or false |
| `machine` | `[device] machine_file`, or the block `[device.machine]` | one key, one type |

**`[device.machine]`**

| Format 3 | Format 4 | Remark |
|---|---|---|
| `fields`, `card`, `computer`, `link` | stays | |

**`[[device.machine.card]]`**

| Format 3 | Format 4 | Remark |
|---|---|---|
| `computer`, `name`, `scatter`, `free_memory_gb`, `launch_us`, `point_ns`, `halo_point_ns`, `band_point_ns`, `outer_point_ns` | stays | |

**`[[device.machine.computer]]`**

| Format 3 | Format 4 | Remark |
|---|---|---|
| `free_memory_gb`, `cores`, `threads` | stays | |

**`[[device.machine.link]]`**

| Format 3 | Format 4 | Remark |
|---|---|---|
| `between`, `scatter`, `delay_us`, `gb_per_s` | stays | |

**`[checkpoint]`**

| Format 3 | Format 4 | Remark |
|---|---|---|
| `keep_last` | stays | false; new beside it: `minutes`, 15 |

**`[[observe]]`, every kind**

| Format 3 | Format 4 | Remark |
|---|---|---|
| `kind` | stays | **R**; `constraint` becomes `constraints` |
| `every` | stays | **R**, today 1.0; new beside it: `name` |

**`[[observe]]`, kind by kind**

| Format 3 | Format 4 | Remark |
|---|---|---|
| `constraints.level`, `constraints.r_in`, `constraints.r_out` | stays | |
| `adm.radius`, `adm.n_theta` | stays | |
| `horizon.puncture` | `horizon.body` | a number or `"common"`; **R** with two holes or more |
| `horizon.r0` | stays | **R** for a hole that is not excised |
| `horizon.level`, `horizon.l_max`, `horizon.max_separation`, `horizon.retry_shrink`, `horizon.centre`, `horizon.fast_below_lapse`, `horizon.fast_every` | stays | |
| `psi4.radius`, `psi4.n_theta` | stays | |
| `waves.radii`, `waves.l_max`, `waves.n_theta` | stays | |
| `fields.fields`, `fields.levels`, `fields.stride`, `fields.precision`, `fields.plane`, `fields.plane_at` | stays | |
| `tracers.placement` | gone | `count`, `points` or `positions` says it already |
| `tracers.integrate_every` | `tracers.integrate_every_steps` | |
| `tracers.points` | stays | always three numbers |
| `tracers.count`, `tracers.rho_min`, `tracers.box_min`, `tracers.box_max`, `tracers.positions`, `tracers.unbound` | stays | |
| `neutrinos.radii`, `neutrinos.n_theta` | stays | |
| `cce_worldtube.radius`, `cce_worldtube.l_max`, `cce_worldtube.n_theta`, `cce_worldtube.centre` | stays | |

The observers `track`, `fluid`, `magnetic`, `noether`, `flrw` and `gw_spectrum` have no keys of their own.

**How I checked that none is missing**

- A script read the 540 lines of `tools/stable-interface/recorded/runfiles.txt`. They hold 239 different names of keys and blocks. Four of them (`amplitude`, `name`, `list`, `nested` under `mod.ANY`)
  belong to a test and are no keys of a file.
- The other 235 and the first column of the tables above were compared in both directions: none is missing.
- The same script collected every key that the 205 run files use. That found 11 names which the recorded list lacks: the numbers of cards, computers and connections under `[device.machine]`. They are in the tables. The recorded list should get them.
- Each new place was looked up in a list of the keys of format 4, and so was every key of the five new files in section 3.
- A throw-away converter that follows the tables turned all 205 files into format 4. Every result has only known keys, and the required ones. For each value in each file I changed that one value: the converted file changed too, except for `placement`, and for a value of `exterior` that does not exist.
  So the mapping loses nothing. This tested keys and values only. It ran no physics and is not the program's reader.
- What this cannot find: a key that the program reads and that is in neither the recorded list nor any file.

## 6. From format 3 to format 4

**The command.** `roemer upgrade FILE...` exists for 2 → 3 and does 3 → 4 in 0.17. It keeps comments, has `--stdout`, and checks its own work. The old name and place of a key stand in the key's row, so the command and the message "this is now called …" come from the same table.

- The program reads format 4 only. For an older file it names the command.
- Format 2 goes to 3 with 0.16, then to 4 with 0.17. In the repository no run file of format 1 or 2 is left.
- The command writes `defaults = "0.16"`. So the file stays short, and hidden values keep their meaning.
- It writes out what is now required. Over the 177 files that is `kappa1` in 104 and `eta` in 87, if question 2 is answered so, and a `name` in 42.

**What it cannot do by itself**

| What | Files of 177 | What happens |
|---|---|---|
| Paths: it does not know in which folder `roemer` used to be started | 38; in 8 the path is already right | the option `--run-from FOLDER`; without it the path is left and a line says so |
| An extension's prefix: it must know which extension the kind belongs to | 8 | run it with the program that has the extension |
| Comments that speak of old names or level numbers | about 40, by a search for words | it lists the lines; a person changes them |
| Scripts that write or read run files | at least two `make_runs.py` and some judges | by hand |

**The files of finished runs.** I propose:
1. All 177 are converted once, in place, under the same name (D65). A test then reads every file of the repository with the present reader.
2. A first comment line names the old format and the commit that holds the file as it ran. So nobody can think that the file was changed after a blind test.
3. The copies inside outputs are never changed (D10). They say what really ran.
4. Texts in 79 Rust files, 12 pages in Markdown and two Python tests also contain run files. They are converted in the same step.

**The proof.** The program of 0.16 reads the old file, the new program the new one. The settings of the two runs must be equal, field by field, for all 205 files. Extensions' files are read by their own program; files whose data are not in the repository are compared without the data.
The regression tests keep their numbers. Digests that contain the text of the run file or the identity of a checkpoint change, and are listed.

The converted files of finished runs cannot continue old checkpoints. Runs that are still going must end with 0.16, or start again.

## 7. Cost and order

Sizes as in `plan_stable_interface.md`: S up to 5 minutes of writing by an agent, M 5 to 15, L 15 to 40. Each step also needs a build and a full suite. The sizes marked * are that plan's or the review's (it uses S, M and L for effort in general); the others are mine and rough.

| | Step | Size | Results |
|---|---|---|---|
| 1 | The report of masses asked for and obtained (RW-13, first step) | S | same |
| 2 | The table of keys, still for format 3, and one reader for all systems (RW-10) | L* | same |
| 3 | One start, continue and branch (RW-10); one description of the saved state (RW-8) | L, M* | same |
| 4 | Format 4: new names in the rows, `defaults`, `system`, `--full`, paths, prefixes | M* | same |
| 5 | `roemer upgrade`, all files converted, the proof of section 6 | M* | same |
| 6 | The reader of format 3 and the upgrade 2 → 3 go; guide written from the table | S | same |
| 7 | Changed defaults for `"0.17"`: one commit each, with the runs they change | S* and test runs | change |
| 8 | Checkpoints compare inputs by content; the output stores the full file and the checksums | S* | same |

- Step 2 comes before 4 on purpose. A mistake in the new reader then shows against files and digests that nobody has touched. The review's prototype of such a table gave the same verdict as today's reader on 87 of 88 files (RW-10).
- Steps 2 to 6 stay on one branch, so that two readers never stand side by side on main (rule 2 of the rebuild).
- One rule for step 2: a new key must not change the identity of a run that does not name it.

**Who needs it**

| Part | Needs |
|---|---|
| One object for the initial data (RW-13, second step) | `[initial_data]` that holds only the state at the start |
| Observers once (RW-9) | `name`, `body`, one list of observers for all systems |
| Extensions in blocks and on the card (RW-12) | prefix, `[extension.NAME]`, one table of keys |
| Moving excision (0.18) | `[[excision]]` with `body`, `[grid.follow]` for `gh` |
| New outer edges (RW-21) | `[boundary]` |
| Equations once, the step as a list, several cards (steps 2 to 4 of the rebuild) | nothing of it; they can go on beside it |

This is a format that can stay. It is no promise that nothing will change: moving excision and the options on trial may still ask for something.

## 8. Questions for the Author

**1. What happens to a file when a default changes in a later version?**
- (a) The file names the version whose defaults it uses, and keeps them (4.3).
- (b) Defaults never change within one format.
- (c) The newest defaults always hold, and `roemer check` says what changed.

*I recommend (a).* D120 needed 19 files edited by hand to keep finished runs as they were; with (a) it would need none. (b) keeps a poor default for years. (c) changes old studies.
The price of (a): one more line per file, a history in the table, and old choices that must be kept or refused by name.

**2. Must the user give `eta` and `kappa1`?** Both are one over a length, so 2.0 and 0.02 fit a mass near 1 only.
- (a) Required.
- (b) As today, and `roemer check` prints them times the mass.
- (c) A default from the mass, such as 2/M.

*I recommend (a).* It changes no result, and it shows two numbers that matter; 104 of 177 files hide `kappa1`. The price: two more lines in a first run file. D65 kept the value of `eta` until runs show a better one; (a) respects that, (c) does not.

**3. Shall holes start with the lapse `"pre_collapsed"` by default?** Today the default is `"one"`. All 54 files with punctures ask for `"pre_collapsed"`.
- (a) Yes, for `defaults = "0.17"` on.
- (b) Leave `"one"`.
- (c) No default: the user must say it.

*I recommend (a).* Every run of ours uses it, and `"one"` stops the run when a hole is near a grid point (the guide's paragraph "Counting levels"). No file of ours changes.

**4. Does the command that converts files stay in the program?** D65 wanted a script that is thrown away, and no old readers.
- (a) `roemer upgrade` converts the format just before the present one. It goes when the next format comes.
- (b) A script for our own files only, then deleted, as in D65.
- (c) The program also reads format 3 directly.

*I recommend (a).* The outputs of finished runs hold format-3 text, and whoever wants to repeat such a run needs it in the new form. The rows of the table give most of it for free. (c) would bring back two meanings of `level` in one program.

## 9. Where the sources disagree

1. **Old formats.** D10 and the guide promise that old files are converted in memory on reading. D65 is later and says the old readers go. This design follows D65. The guide's section "Format versions" must be rewritten with 0.17.
   The guide also says that formats 0 and 1 are not read any more, so only 2 is left to speak of.
2. **Version numbers.** `plan_stable_interface.md` and D86 put format 4 into 0.16. D118 moved it to 0.17.
3. **Names of repeated observers.** That plan says a second `waves` makes the first `waves_1`. In the code the number is the place in the whole list (`series_names` in `solver/src/run/observer.rs`). So `binary_r1.toml` gives `horizon_2` and `horizon_3`.
   The plan also lets the first keep its name without a word; I ask for a `name` on both.
4. **The outer edge.** That plan knows only `[grid] boundary`. `outer_edge` came later (unreleased, for 0.16) and would have been left behind in `[evolution]`. It also has no entry for the third meaning of `spin` (`fuka_hole`).
5. **`"radiative"`** is one rule for the Z4 family and another for `gh` and scalar-Gauss-Bonnet runs (read in `solver/src/spacetime/gh/grid.rs`, `radiative_rhs`).
6. **The solver for punctures.** This branch still has `"finite-difference"` as default, in the code and in `runfiles.txt`. D116 and D120 change it for 0.16.
7. **Keys listed wrongly.** Besides the names in section 5: the observer key `tracers.placement` is read but is not in the guide.
