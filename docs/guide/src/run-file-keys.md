# Every key of a run file

Every table and key of a run file, with the values it may have, its default and its unit. How they work together is told in the
[run-file reference](run-files.md). The program prints a message that names the key when a file has one that is unknown, has a value that is not
allowed, contradicts another key, or would change nothing in the run.

Units: G = c = 1, with a length L of your choice (for stars with a named equation of state or a table, the mass of the Sun: 1.4766 km). A key
in another unit has the unit in its name. A key without a default is required or, with a dash, may be left out: then what it is for is not
done. Numbers are finite, whole numbers 0 or more. The path of a file counts from the folder of the run file.

## The first lines

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `format` | a whole number ≥ 0 | required |  | how the file is written: 4 |
| `defaults` | a string | required |  | the version of the program whose defaults hold, such as "0.18" |
| `system` | "vacuum", "fluid", "complex_scalar", "proca", "cosmology" or "scalar_gauss_bonnet" | required |  | what is evolved |

## The blocks

### `[grid]`

The boxes.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `spacing` | a number > 0 | required | L | spacing of the coarsest level |
| `points` | a whole number ≥ 9 | required |  | points per side of a box; 4k + 1 with refined levels |
| `levels` | a whole number ≥ 1 | `1` |  | nested boxes, the spacing halved from each to the next |
| `centre` | three numbers [x, y, z] | `[0, 0, 0]` | L | centre of the boxes. Only with refined levels, for a star; with `system` = `"vacuum"` or `"fluid"` or `"complex_scalar"` or `"proca"` |
| `follow` | a table | – |  | the refined boxes, one per level, follow a body |
| `chains` | a table | – |  | one box per body on the finer levels, each following it (Proca stars: the boxes stay where they are built) |
| `adaptive` | a table | – |  | adaptive refinement: the boxes of the finer levels are laid out anew from a criterion |

### `[grid.follow]`

The refined boxes, one per level, follow a body.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `body` | a whole number ≥ 1, or "mean" | required |  | the puncture or star that is followed, counted from 1 in the order of the file; or the mean of all |
| `first_level` | a whole number ≥ 2 | `2` |  | the first level that moves |

### `[grid.chains]`

One box per body on the finer levels, each following it (Proca stars: the boxes stay where they are built).

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `first_level` | a whole number ≥ 2 | required |  | from this level on one box per body |
| `points` | a whole number ≥ 9 of the form 4k + 1 | [grid] points |  | points per side of those boxes |
| `common_points` | a whole number ≥ 9 of the form 4k + 1 | [grid] points |  | points per side of the last single box, on the level before first_level. Only with `first_level` above 2 |

### `[grid.adaptive]`

Adaptive refinement: the boxes of the finer levels are laid out anew from a criterion.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `every_steps` | a whole number ≥ 1 | `4` |  | steps of level 1 between two regrids |
| `criterion` | "chi_gradient", "lapse_gradient", "chi_second", "lapse_second" or "none" | `"chi_gradient"` |  | what tags a point |
| `threshold` | a number > 0 | `0.02` |  | a point whose undivided difference exceeds this needs the next finer level. Only without `[grid.adaptive] criterion` = `"none"` |
| `first_level` | a whole number ≥ 2 | that of [grid.chains], else 2 |  | the coarsest level rebuilt |
| `buffer` | a whole number ≥ 0 | `2` |  | parent cells added around every cluster of tagged points |
| `min_box` | a whole number ≥ 9 of the form 4k + 1 | `9` |  | fewest points per side of a box |
| `max_box` | a whole number ≥ 0 | `0` |  | most points per side of a cluster before it is cut (0: no limit) |
| `max_boxes` | a whole number ≥ 1 | `8` |  | most boxes per level |
| `efficiency` | a number > 0 and ≤ 1 | `0.7` |  | least fraction of tagged points in a box |
| `puncture_points` | a whole number ≥ 9 of the form 4k + 1, or 0 | [grid.chains] points, else 0 |  | each puncture also tags a box of this many points |

### `[initial_data]`

The initial data (kind and its keys).

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `kind` | a string | required |  | what the run starts from |

### `[initial_data]` with `kind = "flat"`

Flat space.

No keys of its own.

### `[initial_data]` with `kind = "punctures"`

Black holes as punctures (Brill–Lindquist or Bowen–York).

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `puncture` | a list of tables ([[…]]) | required |  | the black holes, one table each |
| `solver` | "finite_difference" or "spectral" | "spectral" for one or two such holes, else "finite_difference" |  | how the constraint of holes with momentum or spin is solved |
| `n_a` | a whole number from 4 to 64 | `40` |  | spectral: collocation points in A. Only with the spectral solver |
| `n_b` | a whole number from 4 to 64 | `40` |  | spectral: collocation points in B. Only with the spectral solver |
| `n_phi` | a whole number from 1 to 64 | `16` |  | spectral: collocation points in φ. Only with the spectral solver |

### `[[initial_data.puncture]]`

The black holes, one table each.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `bare_mass` | a number > 0 | required | L | the bare mass |
| `position` | three numbers [x, y, z] | required | L | its place at the start |
| `momentum` | three numbers [x, y, z] | `[0, 0, 0]` | L | the Bowen–York momentum |
| `spin` | three numbers [x, y, z] | `[0, 0, 0]` | L² | the Bowen–York spin, an angular momentum |

### `[initial_data]` with `kind = "tov"`

A TOV star.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `k` | a number > 0 | required |  | K of the star's p = K ρ^Γ at the start. Only with `[fluid.eos] kind` = `"gamma_law"` |
| `rho_c` | a number > 0 | required | L⁻² | the central rest-mass density |
| `pressure_factor` | a number > 0.5 and < 1.5 | `1.0` |  | the initial pressure times this |
| `radial_velocity` | a number > -0.5 and < 0.5 | `0.0` | c | a radial velocity a·r/R inside the star, a at its surface |

### `[initial_data]` with `kind = "stars"`

Moving TOV stars, superposed.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `star` | a list of tables ([[…]]) | required |  | the stars, one table each |

### `[[initial_data.star]]`

The stars, one table each.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `k` | a number > 0 | required |  | K of the star's p = K ρ^Γ at the start. Only with `[fluid.eos] kind` = `"gamma_law"` |
| `rho_c` | a number > 0 | required | L⁻² | the central rest-mass density |
| `position` | three numbers [x, y, z] | required | L | its place at the start |
| `velocity` | three numbers [x, y, z] | `[0, 0, 0]` | c | its velocity, below 0.9 of light's |

### `[initial_data]` with `kind = "xcts"`

Extended conformal thin sandwich: black holes or a star.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `puncture` | a list of tables ([[…]]) | – |  | black holes, one table each |
| `star` | a list of tables ([[…]]) | – |  | or one star at the centre |
| `omega` | three numbers [x, y, z] | `[0, 0, 0]` | 1/L | angular velocity of the frame: the shift becomes Ω × r far away |
| `lapse_at_puncture` | a number from 0 to 1 | `0.0` |  | the lapse at the punctures. Only without `[initial_data] star`; without `[gauge] initial` = `"one"` or `"pre_collapsed"` |
| `tolerance` | a number > 0 and < 0.001 | `1e-10` |  | Newton's method ends when the largest update is below this |

`[[initial_data.puncture]]`: as above.

### `[[initial_data.star]]`

Or one star at the centre.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `k` | a number > 0 | required |  | K of the star's p = K ρ^Γ at the start. Only with `[fluid.eos] kind` = `"gamma_law"` |
| `rho_c` | a number > 0 | required | L⁻² | the central rest-mass density |

### `[initial_data]` with `kind = "lorene"`

A binary neutron star imported from LORENE.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `file` | a file's path | required |  | the values of lorene-export |
| `star_centre` | a list of tables ([[…]]) | – |  | the two stars' centres, for boxes that follow them |

### `[[initial_data.star_centre]]`

The two stars' centres, for boxes that follow them.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `position` | three numbers [x, y, z] | required | L | the centre of a star |

### `[initial_data]` with `kind = "boson_star"`

Boson stars of a complex scalar field: solved, boosted and superposed.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `superposition` | "adjusted" or "plain" | "adjusted" for two stars, else "plain" |  | how two stars are put together ("adjusted": Helfer et al. 2021, eq. 45) |
| `dr` | a number > 0 and ≤ 0.05 | `0.001` |  | radial step of the equilibrium solve |
| `star` | a list of tables ([[…]]) | required |  | the stars, one table each |

### `[[initial_data.star]]`

The stars, one table each.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `central_amplitude` | a number > 0 | required |  | A(0) of φ = A(r) e^{i(ωt + phase)} |
| `position` | three numbers [x, y, z] | required | L | its place at the start |
| `velocity` | three numbers [x, y, z] | `[0, 0, 0]` | c | its velocity, below 0.9 of light's |
| `phase` | a number | `0.0` |  | the phase of the field at the start |

### `[initial_data]` with `kind = "proca_star"`

Proca stars of a complex massive vector field: solved, boosted and superposed.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `dr` | a number > 0 and ≤ 0.05 | `0.001` |  | radial step of the equilibrium solve |
| `star` | a list of tables ([[…]]) | required |  | the stars, one table each |

### `[[initial_data.star]]`

The stars, one table each.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `frequency` | a number > 0.8 and < 1 | – |  | ω, on the branch from the Newtonian limit |
| `central_potential` | a number > 0 | – |  | ... or \|Φ\| at the centre |
| `position` | three numbers [x, y, z] | required | L | its place at the start |
| `velocity` | three numbers [x, y, z] | `[0, 0, 0]` | c | its velocity, below 0.9 of light's |
| `phase` | a number | `0.0` |  | the phase of the field at the start |

### `[initial_data]` with `kind = "fuka_hole"`

A single black hole imported from FUKA (evaluated by fuka-export), its inside filled smoothly.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `file` | a file's path | required |  | the values of fuka-export (at the points of roemer fuka-points) |
| `horizon_radius` | a number > 0 | required | L | the coordinate radius of FUKA's excision sphere, the apparent horizon |
| `mass` | a number > 0 | not checked | L | the Christodoulou mass the file must have |
| `dimensionless_spin` | a number > -1 and < 1 | not checked |  | the dimensionless spin the file must have |
| `filling_order` | a whole number from 2 to 7 | `6` |  | derivatives of the filling inside that are the data's at the horizon |

### `[initial_data]` with `kind = "fuka"`

A binary neutron star imported from FUKA (evaluated by fuka-export), checked against the evolution's equation of state.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `file` | a file's path | required |  | the values of fuka-export (at the points of roemer fuka-points) |
| `star_centre` | a list of tables ([[…]]) | – |  | the two stars' centres, as fuka-export --centres prints them |
| `eos_tolerance` | a number > 0 and < 1 | `0.01` |  | the largest relative difference of FUKA's pressure from the evolution's |

`[[initial_data.star_centre]]`: as above.

### `[initial_data]` with `kind = "curvature_perturbation"`

A radiation universe with a Gaussian curvature perturbation ζ (lognormal spectrum), long-wavelength CMC data.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `h0` | a number > 0 | required | 1/L | H₀, the Hubble rate at τ_ini = 1/H₀ (a_ref = 1 there) |
| `a_zeta` | a number ≥ 0 | required |  | A_ζ, the integrated amplitude of the lognormal spectrum |
| `sigma` | a number > 0 | `0.05` |  | σ_ζ, its logarithmic width |
| `k_star` | a number > 0 | required | 1/L | k⋆, its peak |
| `seed` | a whole number ≥ 0 | required |  | the realization; each mode is drawn from the seed and its wave vector |

### `[initial_data]` with `kind = "curvature_bump"`

A radiation universe with a compact curvature perturbation ζ = A exp(−r²/(2w²)), long-wavelength data (for the FLRW exterior).

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `h0` | a number > 0 | required | 1/L | H₀, the Hubble rate at τ_ini = 1/H₀ (a_ref = 1 there) |
| `amplitude` | a number | required |  | A of ζ = A exp(−r²/(2w²)) about the box's centre |
| `width` | a number > 0 | required | L | w, comoving |

### `[initial_data]` with `kind = "flrw"`

The homogeneous radiation-dominated FLRW universe.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `h0` | a number > 0 | required | 1/L | H₀, the Hubble rate at τ_ini = 1/H₀ (a_ref = 1 there) |

### `[boundary]`

The outer edge.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `kind` | "interior_rate", "sommerfeld", "periodic" or "flrw" | `"interior_rate"` |  | the outer edge: outgoing waves with the interior's own rate of change, or alone; repeating after points × spacing; or, for a universe, its outer three layers homogeneous. Required with `system` = `"cosmology"`. Only without `[evolution] cowling` = `true` |
| `fall_off` | a number from 0 to 10 | `1.0` |  | the interior's rate of change is taken times (r_i/r) to this power, r_i being the distance of the nearest point inside from the centre; 3 is exact for a field at rest that falls off as 1/r². Only with `[boundary] kind` = `"interior_rate"`; without `[evolution] cowling` = `true` |

### `[gauge]`

The gauge and the initial gauge.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `lapse` | "1+log", "harmonic" or "frozen" | `"1+log"` |  | the slicing condition. Only without `[evolution] cowling` = `true`; with `system` = `"vacuum"` or `"fluid"` or `"complex_scalar"` or `"proca"` |
| `shift` | "gamma_driver", "harmonic" or "frozen" | `"gamma_driver"` |  | the shift condition. Only without `[evolution] cowling` = `true`; with `system` = `"vacuum"` or `"fluid"` or `"complex_scalar"` or `"proca"` |
| `eta` | a number | required | 1/L | damping of the Gamma driver; 1 to 2 over the mass is usual. Only with `[gauge] shift` = `"gamma_driver"`; without `[evolution] cowling` = `true`; with `system` = `"vacuum"` or `"fluid"` or `"complex_scalar"` or `"proca"` |
| `initial` | "one", "pre_collapsed" or "from_data" | `"from_data"` for data that have a lapse and shift, `"pre_collapsed"` for punctures, else `"one"` |  | the lapse at the start, with zero shift; or the data's own lapse and shift (xcts, lorene, fuka, fuka_hole). With `defaults` before 0.17: `"from_data"` for data that have a lapse and shift, else `"one"`. Only for initial data whose lapse and shift are not fixed |
| `mu_l` | a number ≥ 0 | `4.0` |  | μ_L of the lapse ∂_τα = ℋ_ref α − μ_L a_ref α (K − K_ref). Only with `system` = `"cosmology"` |

### `[evolution]`

Time, Courant factor, dissipation, the formulation and its damping.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `t_end` | a number > 0 | required | L | the run ends here |
| `courant` | a number > 0 and ≤ 0.5 | `0.25` |  | time step / spacing, both of the coarsest level |
| `dissipation` | a number from 0 to 1 | `0.1` |  | the Kreiss–Oliger factor of the dissipation. Only without `[evolution] cowling` = `true` |
| `dissipation_shift_weight` | a number from 0 to 10 | `0.0` |  | adds this times \|βⁱ\| to the dissipation along xⁱ (0: off). Only without `[evolution] cowling` = `true` |
| `cowling` | true or false | `false` |  | stars: the spacetime stays fixed, only the fluid evolves. Only with `system` = `"fluid"` |
| `formulation` | "z4c", "ccz4", "z4cc" or "bssn" | `"z4c"` |  | the form of Einstein's equations. Only without `[evolution] cowling` = `true` |
| `damping` | a table | – |  | the damping of the constraints; positive values damp. Only without `[evolution] cowling` = `true` |
| `impose_algebraic_constraints` | true or false | `false` |  | det γ̃ = 1 and tr Ã = 0 after every step. Only without `[evolution] cowling` = `true` |
| `ricci_gamma` | "evolved" or "from_metric" | `"evolved"` |  | which Γ stands without a derivative in the conformal Ricci tensor ("from_metric": as published). Only with `[evolution] formulation` = `"z4c"`; without `[evolution] cowling` = `true` |
| `dissipation_weight` | "one" or "sqrt_chi" | `"one"` |  | "sqrt_chi": the dissipation times √χ at each point. Only with `[evolution] dissipation` other than 0 or with `[evolution] dissipation_shift_weight` other than 0; without `[evolution] cowling` = `true` |
| `join_order` | a whole number from 4 to 6 | `4` |  | runs without a fluid: points per axis of the interpolation by which a finer box takes its edge from its parent, 4 or 6. Only with `[grid] levels` above 1 |
| `join_uncopied` | a whole number from 0 to 8 | `1` |  | runs without a fluid: layers of the coarser points inside the edge of a finer box that keep their own values when the others take the finer box's. Only with `[grid] levels` above 1 |
| `join_refill` | true or false | `false` |  | runs without a fluid: a finer box takes its edge once more when its parent has taken the values of its boxes; acts with join_uncopied = 0, with join_order = 6 up to 1. Only with `[grid] levels` above 1 |
| `hubble_courant` | a number > 0 | `0.01` |  | C_H of Δτ = min(C_CFL Δx, C_H/ℋ_ref). Only with `system` = `"cosmology"` |

### `[evolution.damping]`

The damping of the constraints; positive values damp.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `kappa1` | a number ≥ 0 | required | 1/L | κ₁ of the constraint damping; 0.02 over the mass is usual. Only without `[evolution] formulation` = `"bssn"` |
| `kappa2` | a number | `0.0` |  | κ₂ of the constraint damping. Only without `[evolution] formulation` = `"bssn"` |
| `divide_by_lapse` | true or false | `false` |  | κ₁/α in the place of κ₁. Only without `[evolution] formulation` = `"bssn"`; with `[evolution.damping] kappa1` other than 0 |
| `kappa3` | a number from 0 to 1 | `1.0` |  | κ₃ of CCZ4: how much of Z there is in the terms with the shift's derivatives; 1 is the covariant system, 0.5 the usual choice with a black hole. Only with `[evolution] formulation` = `"ccz4"` |
| `gauss` | a number ≥ 0 | `1.0` |  | damping rate of the Proca field's Gauss constraint. Only with `system` = `"proca"` |

### `[device]`

Where the run is computed (not part of the checkpoint identity).

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `kind` | "cpu" or "gpu" | `"cpu"` |  | where the run is computed |
| `ram_expansion` | true or false | `false` |  | what does not fit the card waits in main memory: the coarse boxes of a refinement tree, or a universe's box. Only with `[device] kind` = `"gpu"` |
| `memory_budget_gb` | a number > 0 | – | GB | the card's memory to plan the run for, in place of its free memory less 1 GB. Only with `[device] ram_expansion` = `true` |
| `gpus` | a whole number, "all" or a list of whole numbers | `1` |  | how many cards, "all" of them, or a list of their numbers. Only with `[device] kind` = `"gpu"` |
| `block_points` | a whole number ≥ 8 | chosen for the cards |  | about how many points per side a block of a box has on several cards. Only with `[device] kind` = `"gpu"` |
| `computers` | a list of strings | – |  | black holes, boson and Proca stars, light and other fields, stars on refinement trees and cosmological runs: another computer whose cards take part, as ["192.168.1.2:4040"], where `roemer assist` listens. Only with `[device] kind` = `"gpu"` |
| `machine` | a table | – |  | numbers of the cards and connections given in place of measured ones. Only with `[device] kind` = `"gpu"` |
| `machine_file` | a file's path | – |  | ... or a file with those tables. Only with `[device] kind` = `"gpu"`; without `[device] machine` |

### `[device.machine]`

Numbers of the cards and connections given in place of measured ones.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `computer` | a list of tables ([[…]]) | – |  | the computers: first the one with the run |
| `card` | a list of tables ([[…]]) | – |  | the cards in their order, first those of the computer with the run |
| `link` | a list of tables ([[…]]) | – |  | the connections |
| `fields` | a whole number ≥ 22 | `22` |  | fields per point for which the times were measured |

### `[[device.machine.computer]]`

The computers: first the one with the run.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `free_memory_gb` | a number > 0 | – | GB | free memory of the processor |
| `cores` | a number > 0 | – |  | cores of the processor (reported only) |
| `threads` | a number > 0 | – |  | threads of the processor (reported only) |

### `[[device.machine.card]]`

The cards in their order, first those of the computer with the run.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `computer` | a whole number from 0 to 1 | `0` |  | 0: of the computer with the run, 1: of the other one |
| `name` | a string | – |  | the card's name |
| `scatter` | a number > 0 | – |  | how far the timings scattered |
| `free_memory_gb` | a number > 0 | – | GB | what the run may take of the card's memory |
| `launch_us` | a number ≥ 0 | – | µs | for every launch of a stage, beyond the time of its points |
| `point_ns` | a number > 0 | – | ns | per point and stage |
| `halo_point_ns` | a number > 0 | – | ns | per point of a border packed and unpacked |
| `band_point_ns` | a number > 0 | – | ns | per point of a box's outer band filled from its parent |
| `outer_point_ns` | a number ≥ 0 | – | ns | more per point and stage at the outer boundary |

### `[[device.machine.link]]`

The connections.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `between` | any value | required |  | two cards such as [0, 1], "cards" (any two of one computer) or "computers" |
| `scatter` | a number > 0 | – |  | how far the timings scattered |
| `delay_us` | a number ≥ 0 | – | µs | the delay of a copy |
| `gb_per_s` | a number > 0 | – | GB/s | the speed, each way |

### `[checkpoint]`

How often the state is saved, and what a completed run keeps (not part of the checkpoint identity).

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `keep_last` | true or false | `false` |  | a completed run keeps a checkpoint at t_end, which a run file with a later t_end continues (`roemer run --from`); not for a universe |
| `minutes` | a number > 0 | `15.0` | min | the time between two checkpoints |

### `[fluid]`

The fluid's numerics and equation of state.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `eos` | a table | required |  | the equation of state |
| `reconstruction` | "mc", "wenoz", "ppm" or "mp5" | `"mc"` |  | reconstruction at the cell faces |
| `riemann` | "hlle" or "hllc" | `"hlle"` |  | the Riemann solver (with a magnetic field "hlle" only) |
| `positivity` | true or false | `false` |  | the positivity-preserving flux limiter of the rest-mass density |
| `prolongation` | "mc" or "minmod" | `"mc"` |  | refined grids: how a box's ghost cells come from its parent. Only with refined levels, for a star |
| `coupling` | "fourth_order" | – |  | how the metric comes from the grid's points to the cells and their faces, and the stress-energy back; without this key by the mean of the nearest neighbours. Only with refined levels, for a star |
| `excision_lapse` | a number ≥ 0 and < 1 | `0.2` |  | inside an apparent horizon the fluid is held at the atmosphere where the lapse is below this (0: off) |
| `atmosphere` | a table | – |  | how the atmosphere is held |
| `magnetic` | a table | – |  | the magnetic field (ideal GRMHD); without this table there is none |

### `[fluid.eos]`

The equation of state.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `kind` | "gamma_law", "piecewise", "tabulated" or "from_data" | required |  | a gas p = (Γ − 1) ρ ε; a piecewise polytrope with a thermal part; a table; or that of the initial data (lorene) |
| `gamma` | a number > 1 | required |  | Γ of the gas. Only with `kind` = `"gamma_law"` |
| `name` | "sly", "apr4", "fps", "wff1", "eng", "mpa1", "ms1", "ms1b", "h4", "alf2" or "gamma2" | – |  | a piecewise polytrope that the program knows (Read et al. 2009). Only with `kind` = `"piecewise"` |
| `k0` | a number | – |  | K of the first piece. Only with `kind` = `"piecewise"`. Required without `name`. Only without `name` |
| `gammas` | a list of numbers | – |  | Γ of each piece. Only with `kind` = `"piecewise"`. Required without `name`. Only without `name` |
| `densities` | a list of numbers | – | L⁻² | the densities between the pieces. Only with `kind` = `"piecewise"`. Only without `name` |
| `gamma_th` | a number > 1 and < 3 | `1.75` |  | Γ of the thermal part. Only with `kind` = `"piecewise"` |
| `table` | a file's path | required |  | a stellarcollapse.org table (HDF5). Only with `kind` = `"tabulated"` |
| `cold_temperature_mev` | a number > 0 | `0.01` | MeV | the stars' temperature. Only with `kind` = `"tabulated"` |
| `atm_temperature_mev` | a number > 0 | `0.01` | MeV | the atmosphere's temperature. Only with `kind` = `"tabulated"` |
| `atm_ye` | a number | β-equilibrium at its density |  | the atmosphere's electron fraction. Only with `kind` = `"tabulated"` |

### `[fluid.atmosphere]`

How the atmosphere is held.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `rho_atm` | a number > 0 | required | L⁻² | the atmosphere's density, of every star |
| `threshold` | a number ≥ 1 | `100.0` |  | a cell with D at or below this × rho_atm is reset |
| `reset_below` | a number > 0 | 1e4 rho_atm | L⁻² | failed recoveries below this density become atmosphere |
| `cold_below` | a number > 0 | 1e6 rho_atm | L⁻² | failed recoveries below this density take the cold recovery |
| `pressure_floor` | a number > 0 | `1e-16` | L⁻² | the lowest pressure of the recovery |
| `profile` | a table | – |  | a floor that falls off as (r0/r)^power beyond r0 |
| `failed_recovery` | "keep_density" or "atmosphere" | "atmosphere" with a magnetic field, else "keep_density" |  | what a failed recovery below reset_below keeps |
| `rho_floor` | a number > 0, or "table" | – | L⁻² | the profile never falls below this density, or the table's lowest. Only with `[fluid.atmosphere] profile` |
| `temperature_power` | a number > 0 | – |  | with a table: the atmosphere's temperature falls as (r0/r)^this beyond r0. Only with `[fluid.atmosphere] profile` |

### `[fluid.atmosphere.profile]`

A floor that falls off as (r0/r)^power beyond r0.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `r0` | a number > 0 | required | L | where the fall begins |
| `power` | a number ≥ 0 | required |  | its power |

### `[fluid.magnetic]`

The magnetic field (ideal GRMHD); without this table there is none.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `a_b` | a number | – |  | the initial field by its amplitude A_b |
| `b_max` | a number ≥ 0 | – | 1/L | ... or by its largest \|B\| |
| `e_mag` | a number ≥ 0 | – | L | ... or by its energy |
| `p_cut` | a number ≥ 0 and < 1 | `0.04` |  | P_cut of the initial field / the star's central pressure. Only with `a_b` or `b_max` or `e_mag` |
| `n_s` | a number ≥ 1 | `2.0` |  | the exponent of A_φ ∝ max(P − P_cut, 0)^n_s. Only with `a_b` or `b_max` or `e_mag` |
| `xi` | a number ≥ 0 | 1.5 / the coarsest time step | 1/L | damping of the generalised Lorenz gauge |
| `w_max` | a number > 1, or 0 | `10.0` |  | cap of the Lorentz factor after the recovery (0: none) |
| `p_limits` | true or false | `true` |  | the limits of the pressure after the recovery |
| `outer_boundary` | "extrapolate", "gradient" or "fixed" | `"extrapolate"` |  | the vector potential in the outermost ghost cells |

### `[complex_scalar]`

The equation of the complex scalar field.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `potential` | "mini", "self_interacting" or "solitonic" | `"mini"` |  | V(\|φ\|²): \|φ\|², with ½λ\|φ\|⁴ added, or \|φ\|²(1 − 2\|φ\|²/σ₀²)² |
| `lambda` | a number | required |  | λ of the self-interacting potential. Only with `potential` = `"self_interacting"` |
| `sigma0` | a number > 0 | required |  | σ₀ of the solitonic potential. Only with `potential` = `"solitonic"` |

### `[[observe]]`

The observers ([[observe]]).

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `kind` | a string | required |  | what is measured |
| `name` | a string | the kind |  | the name of its series in the output; needed with two observers of one kind |
| `every` | a number > 0 | required | L | the time between two outputs |

### `[[observe]]` with `kind = "constraints"`

Hamiltonian and momentum constraints (RMS).

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `level` | a whole number ≥ 0 | the finest |  | the level that is read (1: the coarsest). Only with `system` = `"vacuum"` or `"fluid"` or `"complex_scalar"` or `"proca"` |
| `r_in` | a number | `0.0` | L | inner radius of the shell. Only with `system` = `"vacuum"` or `"fluid"` or `"complex_scalar"` or `"proca"` |
| `r_out` | a number, or inf | 0.8 × the level's half-width | L | its outer radius. Only with `system` = `"vacuum"` or `"fluid"` or `"complex_scalar"` or `"proca"` |

### `[[observe]]` with `kind = "adm"`

ADM mass and angular momentum.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `radius` | a number | 0.8 × the coarsest half-width, at most 4 cells from its face | L | radius of the sphere |
| `n_theta` | a whole number ≥ 0 | 48 |  | rings of the sphere, 2 n_theta points on each |

### `[[observe]]` with `kind = "horizon"`

Apparent horizons.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `level` | a whole number ≥ 0 | the finest |  | the level that is read (1: the coarsest) |
| `body` | a whole number ≥ 0, or "common" | about the centre |  | the black hole about which it is searched, as it moves, counted from 1; or "common", the surface round all of them. Required with two or more punctures |
| `r0` | a number | required | L | the first search starts at 1.3 × this radius |
| `l_max` | a whole number ≥ 0 | 6; in runs of a fluid 4 |  | the highest l of the surface |
| `max_separation` | a number, or inf | 3 × their total mass | L | a common horizon is searched once the holes are closer than this. Only with `body` = `"common"` |
| `retry_shrink` | a number | – |  | a failed search for it is repeated once the separation has fallen by this factor. Only with `body` = `"common"` |
| `centre` | three numbers [x, y, z] | [grid] centre | L | where the first search is centred. Only for a fluid on refined levels |
| `fast_below_lapse` | a number | `0.3` |  | with the lapse at the centre below this the searches come every fast_every (0: off). Only for a fluid on refined levels |
| `fast_every` | a number | every / 4 | L | ... at least one coarse step. Only for a fluid on refined levels |

### `[[observe]]` with `kind = "track"`

Punctures' or stars' positions.

No keys of its own.

### `[[observe]]` with `kind = "psi4"`

Ψ₄ and the radiated energy.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `radius` | a number | 0.8 × the coarsest half-width, at most 6 cells from its face | L | radius of the sphere |
| `n_theta` | a whole number ≥ 0 | 48 |  | rings of the sphere, 2 n_theta points on each |

### `[[observe]]` with `kind = "waves"`

Ψ₄ modes at extraction radii.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `radii` | a list of numbers | one, as psi4's radius | L | radii of the spheres |
| `l_max` | a whole number ≥ 0 | `4` |  | the highest l of the modes |
| `n_theta` | a whole number ≥ 0 | 48, or 2 l_max + 4 if that is more |  | rings of the sphere, 2 n_theta points on each |

### `[[observe]]` with `kind = "fluid"`

The fluid's central and total values.

No keys of its own.

### `[[observe]]` with `kind = "fields"`

3D output (XDMF + HDF5).

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `fields` | a list of strings | alpha, chi, K, H, and with a fluid rho; phi and alpha in scalar–Gauss–Bonnet runs |  | the fields written |
| `levels` | "all" or a list of whole numbers | `"all"` |  | the levels written |
| `stride` | a whole number ≥ 1 | `1` |  | every so many points |
| `precision` | "double" or "single" | `"double"` |  | of the numbers in the file |
| `plane` | "xy", "xz" or "yz" | the volume |  | only the points on this plane |
| `plane_at` | a number | the grid's centre | L | where the plane crosses the third axis. Only with `plane` |

### `[[observe]]` with `kind = "tracers"`

Tracer particles.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `count` | a whole number ≥ 1 | – |  | how many tracers, placed by rest mass |
| `points` | three whole numbers [nx, ny, nz] | – |  | ... or on a lattice: its points along each axis |
| `positions` | a list of [x, y, z] | – | L | ... or where you say |
| `rho_min` | a number | 100 rho_atm by rest mass, none on a lattice | L⁻² | only where the density is above this. Only with `count` or `points` |
| `box_min` | three numbers [x, y, z] | – | L | a corner of the lattice. Required with `points`. Only with `points` |
| `box_max` | three numbers [x, y, z] | – | L | the opposite corner. Required with `points`. Only with `points` |
| `integrate_every_steps` | a whole number ≥ 1 | `1` |  | steps of level 1 between two moves of the tracers |
| `unbound` | "bernoulli" or "geodesic" | `"bernoulli"` |  | when a tracer counts as unbound: −h u_t > 1 or −u_t > 1 |

### `[[observe]]` with `kind = "magnetic"`

The magnetic field: E_mag, div B, max |B| ([fluid.magnetic]).

No keys of its own.

### `[[observe]]` with `kind = "noether"`

The Noether charge of the complex scalar field (N, max |φ|) or the Proca field (Q, max |Φ|).

No keys of its own.

### `[[observe]]` with `kind = "neutrinos"`

The neutrino luminosities, number rates and mean energies.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `radii` | a list of numbers | 0.8 × the coarsest half-width | L | radii of the spheres, inside the coarsest level. Only with `[neutrinos] scheme` = `"m1"` |
| `n_theta` | a whole number ≥ 0 | `16` |  | rings of a sphere, 2 n_theta points on each. Only with `[neutrinos] scheme` = `"m1"` |

### `[[observe]]` with `kind = "flrw"`

The proper-volume scale factor, Hubble rate, lapse and density against the FLRW reference.

No keys of its own.

### `[[observe]]` with `kind = "gw_spectrum"`

Ω_GW(k): the metric estimator, and the Ã_ij variant in its series ending in _at.

No keys of its own.

### `[[observe]]` with `kind = "cce_worldtube"`

The metric on a worldtube for Cauchy-characteristic extraction (roemer cce).

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `radius` | a number > 0 | required | L | the worldtube's radius |
| `l_max` | a whole number from 4 to 48 | `16` |  | angular resolution of the record |
| `n_theta` | a whole number from 0 to 512 | 48, or 2 (l_max + 1) if that is more |  | rings of the sphere the record is read from, 2 n_theta points on each; at least l_max + 1 |
| `centre` | three numbers [x, y, z] | [grid] centre | L | the sphere's centre |

### `[neutrinos]`

Neutrinos: leakage or M1 transport (a tabulated equation of state).

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `scheme` | "leakage" or "m1" | required |  | leakage, or the two-moment transport (M1) |
| `processes` | a list of "beta", "pair", "plasmon" or "bremsstrahlung" | all four |  | the reactions counted. Only with `scheme` = `"leakage"` or `"m1"` |
| `nucleon_blocking` | "one" or "both" | `"one"` |  | the beta processes are slowed by the final states of one nucleon, or of both, as Ruffert et al. 1996 have it (A13, A14). Only with `scheme` = `"leakage"` or `"m1"` |
| `sweeps` | a whole number ≥ 1 | `1` |  | optical-depth sweeps per box step. Only with `scheme` = `"leakage"` |
| `initial_sweeps` | a whole number ≥ 0 | `2048` |  | at most this many sweeps at the start. Only with `scheme` = `"leakage"` |
| `initial_tolerance` | a number > 0 | `1e-8` |  | the sweeps at the start end when the relative change is below this. Only with `scheme` = `"leakage"` |
| `diffusion_factor` | a number > 0 | `6.0` |  | D in t_diff = D τ²/(c κ). Only with `scheme` = `"leakage"` |
| `closure` | "minerbo" or "eddington" | `"minerbo"` |  | the closure of the moments ("eddington": χ = 1/3). Only with `scheme` = `"m1"` |
| `opacity_correction` | true or false | `true` |  | κ times (mean energy / equilibrium mean energy)². Only with `scheme` = `"m1"` |
| `correction_max` | a number ≥ 1 | `100.0` |  | ... within [1/this, this]. Only with `scheme` = `"m1"`. Only with `[neutrinos] opacity_correction` = `true` |
| `tolerance` | a number > 0 and < 0.01 | `1e-10` |  | Newton's method for the implicit sources: its relative tolerance. Only with `scheme` = `"m1"` |
| `iterations` | a whole number ≥ 1 | `30` |  | ... and at most this many iterations, then χ = 1/3. Only with `scheme` = `"m1"` |
| `initial` | "zero" or "equilibrium" | `"zero"` |  | the radiation at the start ("equilibrium": trapped, with the matter). Only with `scheme` = `"m1"` |
| `weak_equilibrium` | true or false | `true` |  | where equilibration is faster than the step, the blackbody at the weak equilibrium of matter and trapped neutrinos (Radice et al. 2022). Only with `scheme` = `"m1"` |

## The generalized harmonic formulation

With `system = "vacuum"` and `[evolution] formulation = "gh"`.

### `[grid]`

The boxes.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `spacing` | a number > 0 | required | L | spacing of the coarsest level |
| `points` | a whole number from 11 to 100000 | required |  | points per side of every box; 4k + 1 with refined levels |
| `levels` | a whole number from 1 to 60 | `1` |  | nested boxes, the spacing halved from each to the next |
| `centre` | three numbers [x, y, z] | `[0, 0, 0]` | L | centre of the boxes |
| `follow` | a table | – |  | the refined boxes follow the black hole. Only with `[grid] levels` above 1; with `[initial_data] kind` = `"kerr_schild"` or `"harmonic_schwarzschild"` |

### `[grid.follow]`

The refined boxes follow the black hole.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `body` | a whole number from 1 to 1 | required |  | the black hole, counted from 1 |

### `[initial_data]`

The initial data (kind and its keys).

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `kind` | a string | required |  | what the run starts from |

### `[initial_data]` with `kind = "flat"`

Flat space.

No keys of its own.

### `[initial_data]` with `kind = "kerr_schild"`

A black hole in Kerr–Schild coordinates.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `mass` | a number > 0 | required | L | the mass |
| `kerr_a` | a number | `0.0` | L | the spin's length a = J/M, along z; below the mass |
| `position` | three numbers [x, y, z] | required | L | its place at the start |
| `velocity` | three numbers [x, y, z] | `[0, 0, 0]` | c | its velocity, below light's |

### `[initial_data]` with `kind = "harmonic_schwarzschild"`

A black hole without spin in harmonic coordinates: its horizon is at radius M, not 2M.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `mass` | a number > 0 | required | L | the mass |
| `position` | three numbers [x, y, z] | required | L | its place at the start |
| `velocity` | three numbers [x, y, z] | `[0, 0, 0]` | c | its velocity, below light's |

### `[initial_data]` with `kind = "gauge_wave"`

The gauge wave, a test.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `amplitude` | a number > -1 and < 1 | required |  | the wave's amplitude |

### `[initial_data]` with `kind = "linear_wave"`

A linear wave, a test.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `amplitude` | a number > -1 and < 1 | required |  | the wave's amplitude |

### `[boundary]`

The outer edge.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `kind` | "sommerfeld", "fixed" or "constraint_preserving" | `"fixed"` for a black hole at rest, else `"sommerfeld"` |  | the outer edge: outgoing waves, its first values kept, or the constraints held at zero there (on the processor; it needs constraint damping, a small shift at the edge and shorter steps) |

### `[gauge]`

The gauge source.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `source` | "initial" or "harmonic" | `"initial"` |  | H_a: that of the data, kept, or zero |
| `mu_l` | a number | `0.0` | 1/L | μ_L of the damped-wave gauge (Lindblom & Szilágyi 2009) |
| `mu_s` | a number | `0.0` | 1/L | μ_S of the damped-wave gauge |
| `exponent` | a number | `0.5` |  | the power of det γ in μ_L's term. Only with `[gauge] mu_l` other than 0 |
| `fit_start` | true or false | `false` |  | at the start, ∂_t of lapse and shift are set so that C_a = H_a + Γ_a is 0 for this source; the metric and the extrinsic curvature stay. Only with `[gauge] source` = `"harmonic"` or with `[gauge] mu_l` other than 0 or with `[gauge] mu_s` other than 0 |

### `[evolution]`

Time, Courant factor, dissipation and the constraint damping.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `formulation` | "gh" | required |  | the form of Einstein's equations |
| `t_end` | a number > 0 | required | L | the run ends here |
| `courant` | a number > 0 and ≤ 0.75 | `0.25` |  | time step / spacing, both of the coarsest level |
| `dissipation` | a number ≥ 0 | `0.1` |  | the Kreiss–Oliger factor of the dissipation |
| `difference_order` | a whole number from 4 to 6 | `4` |  | order of the differences in space, 4 or 6; 6 is for a black hole at rest without spin, with the edge "fixed", on the processor |
| `join_order` | a whole number from 4 to 6 | `4` |  | points per axis of the interpolation by which a finer box takes its edge from its parent, 4 or 6; 6 is for a black hole at rest without spin, on the processor. Only with `[grid] levels` above 1 |
| `shift_term` | true or false | true with [[excision]] scheme = "copy", else false |  | a term against the growth of the shortest waves inside the horizon |
| `damping` | a table | – |  | the damping of the constraints |

### `[evolution.damping]`

The damping of the constraints.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `gamma0` | a number ≥ 0 | 1/mass of the black hole | 1/L | the constraint damping γ₀, about 1/M. Required without `[initial_data] kind` = `"kerr_schild"` or `"harmonic_schwarzschild"`. With `defaults` before 0.17: `0.0` |

### `[[excision]]`

The sphere cut out inside the horizon; needed by a black hole.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `body` | a whole number from 1 to 1 | required |  | the black hole, counted from 1 |
| `radius` | a number > 0 | required | L | radius of the excised sphere about the black hole |
| `from_horizon` | true or false | `false` |  | each horizon found sets the radius, to buffer × its mean radius, and the centre. Only with an `[[observe]]` of kind = `"horizon"` |
| `buffer` | a number > 0 and < 1 | `0.75` |  | the excised radius / the horizon's mean radius. Only with `from_horizon` = `true` |
| `scheme` | "copy" or "one_sided" | `"copy"` |  | copied time derivatives (Alcubierre & Brügmann 2001), or one-sided differences |

### `[device]`

Where the run is computed. It takes one card: `gpus` can only be 1, and the keys that share a run between cards or computers are refused.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `kind` | "cpu" or "gpu" | `"cpu"` |  | where the run is computed |
| `gpus` | a whole number, "all" or a list of whole numbers | `1` |  | how many cards, "all" of them, or a list of their numbers. Only with `[device] kind` = `"gpu"` |
| `block_points` | a whole number ≥ 8 | chosen for the cards |  | about how many points per side a block of a box has on several cards. Only with `[device] kind` = `"gpu"` |
| `computers` | a list of strings | – |  | black holes, boson and Proca stars, light and other fields, stars on refinement trees and cosmological runs: another computer whose cards take part, as ["192.168.1.2:4040"], where `roemer assist` listens. Only with `[device] kind` = `"gpu"` |
| `machine` | a table | – |  | numbers of the cards and connections given in place of measured ones. Only with `[device] kind` = `"gpu"` |
| `machine_file` | a file's path | – |  | ... or a file with those tables. Only with `[device] kind` = `"gpu"`; without `[device] machine` |

`[device.machine]`: as above.

### `[checkpoint]`

How often the state is saved, and what a completed run keeps.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `keep_last` | true or false | `false` |  | a completed run keeps a checkpoint at t_end, which a run file with a later t_end continues (`roemer run --from`); not for a universe |
| `minutes` | a number > 0 | `15.0` | min | the time between two checkpoints |

### `[[observe]]`

The observers ([[observe]]).

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `kind` | a string | required |  | what is measured |
| `name` | a string | the kind |  | the name of its series in the output; needed with two observers of one kind |
| `every` | a number > 0 | required | L | the time between two outputs |

### `[[observe]]` with `kind = "constraints"`

The constraints outside the horizon.

No keys of its own.

### `[[observe]]` with `kind = "horizon"`

The apparent horizon, on the finest box.

No keys of its own.

### `[[observe]]` with `kind = "metric_error"`

The metric against the exact solution, over a shell about the black hole.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `r_min` | a number ≥ 0 | required | L | the shell's inner radius about the exact centre of the black hole |
| `r_max` | a number > 0 | required | L | the shell's outer radius, inside the grid |

## Scalar–Gauss–Bonnet gravity

With `system = "scalar_gauss_bonnet"`.

### `[grid]`

The boxes, about the origin.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `spacing` | a number > 0 | required | L | spacing of the coarsest level |
| `points` | a whole number from 13 to 100000 of the form 4k + 1 | required |  | points per side of every box; 4k + 1 with refined levels |
| `levels` | a whole number from 1 to 60 | `1` |  | nested boxes, the spacing halved from each to the next |

### `[initial_data]`

The initial data (kind and its keys).

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `kind` | a string | required |  | what the run starts from |

### `[initial_data]` with `kind = "kerr_schild"`

A black hole at rest at the origin, without a scalar.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `mass` | a number > 0 | required | L | the mass |
| `kerr_a` | a number | `0.0` | L | the spin's length a = J/M, along z; below the mass |

### `[scalar_gauss_bonnet]`

The theory: the scalar's coupling, and where it is switched off.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `lambda` | a number | required | L² | λ of the coupling β(φ) = λφ |
| `switch_off` | a list of numbers | required | L | the coupling falls to 0 between these two radii, both inside the horizon. Only with `scalar_scheme` = `"centred"` |
| `scalar_scheme` | "centred" or "upwind" | `"centred"` |  | how the scalar is evolved: with its time derivative and centred differences, or with its derivative along the normal, differences that lean along the shift, and the complete coupling down to the excised sphere |

### `[boundary]`

The outer edge.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `kind` | "sommerfeld" | `"sommerfeld"` |  | the outer edge: outgoing waves |

### `[gauge]`

The modified harmonic gauge.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `a_tilde` | a number ≥ 0 | `0.2` |  | Ã of the auxiliary metrics of the modified gauge |
| `a_hat` | a number ≥ 0 | `0.4` |  | Â of the auxiliary metrics |

### `[evolution]`

Time, Courant factor, dissipation and the constraint damping.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `t_end` | a number > 0 | required | L | the run ends here |
| `courant` | a number > 0 and ≤ 0.75 | `0.25` |  | time step / spacing, both of the coarsest level |
| `dissipation` | a number ≥ 0 | `0.5` |  | the Kreiss–Oliger factor of the dissipation |
| `shift_term` | true or false | `true` |  | a term against the growth of the shortest waves inside the horizon |
| `damping` | a table | – |  | the damping of the constraints |

### `[evolution.damping]`

The damping of the constraints.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `kappa` | a number ≥ 0 | 1 / mass | 1/L | the constraint damping |

### `[[excision]]`

The sphere cut out inside the horizon.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `body` | a whole number from 1 to 1 | required |  | the black hole, counted from 1 |
| `radius` | a number | required | L | radius of the excised sphere, between the ring singularity and the horizon |

### `[device]`

Where the run is computed. It takes one card: `gpus` can only be 1, and the keys that share a run between cards or computers are refused.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `kind` | "cpu" or "gpu" | `"cpu"` |  | where the run is computed |
| `gpus` | a whole number, "all" or a list of whole numbers | `1` |  | how many cards, "all" of them, or a list of their numbers. Only with `[device] kind` = `"gpu"` |
| `block_points` | a whole number ≥ 8 | chosen for the cards |  | about how many points per side a block of a box has on several cards. Only with `[device] kind` = `"gpu"` |
| `computers` | a list of strings | – |  | black holes, boson and Proca stars, light and other fields, stars on refinement trees and cosmological runs: another computer whose cards take part, as ["192.168.1.2:4040"], where `roemer assist` listens. Only with `[device] kind` = `"gpu"` |
| `machine` | a table | – |  | numbers of the cards and connections given in place of measured ones. Only with `[device] kind` = `"gpu"` |
| `machine_file` | a file's path | – |  | ... or a file with those tables. Only with `[device] kind` = `"gpu"`; without `[device] machine` |

`[device.machine]`: as above.

### `[checkpoint]`

How often the state is saved, and what a completed run keeps.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `keep_last` | true or false | `false` |  | a completed run keeps a checkpoint at t_end, which a run file with a later t_end continues (`roemer run --from`); not for a universe |
| `minutes` | a number > 0 | `15.0` | min | the time between two checkpoints |

### `[[observe]]`

The observers ([[observe]]).

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `kind` | a string | required |  | what is measured |
| `name` | a string | the kind |  | the name of its series in the output; needed with two observers of one kind |
| `every` | a number > 0 | required | L | the time between two outputs |

### `[[observe]]` with `kind = "horizon"`

The scalar on the horizon, its area, masses and angular momentum.

No keys of its own.

### `[[observe]]` with `kind = "constraints"`

The constraint C_a on the finest box outside the horizon.

No keys of its own.

### `[[observe]]` with `kind = "fields"`

3D output (XDMF + HDF5).

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `fields` | a list of strings | alpha, chi, K, H, and with a fluid rho; phi and alpha in scalar–Gauss–Bonnet runs |  | the fields written |
| `levels` | "all" or a list of whole numbers | `"all"` |  | the levels written |
| `stride` | a whole number ≥ 1 | `1` |  | every so many points |
| `precision` | "double" or "single" | `"double"` |  | of the numbers in the file |
| `plane` | "xy", "xz" or "yz" | the volume |  | only the points on this plane |
| `plane_at` | a number | the grid's centre | L | where the plane crosses the third axis. Only with `plane` |
