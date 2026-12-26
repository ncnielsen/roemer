# Every key of a run file

Every table and key of a format-3 run file, with the values it may have, its default and its unit. How they work together is told in the
[run-file reference](run-files.md). The program prints a message that names the key when a file has one that is unknown, has a value that is not
allowed, contradicts another key, or would change nothing in the run.

Units: G = c = 1, with a length L of your choice (for stars, the mass of the Sun: 1.4766 km). A key without a default is needed or, with a
dash, may be left out: then what it is for is not done. Numbers are finite, whole numbers 0 or more.

## Run files

### `[grid]`

The boxes.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `spacing` | a number > 0 | required | L | spacing of the coarsest level |
| `points` | a whole number ≥ 9 | required |  | points per side of a box; 4k + 1 with refined levels |
| `levels` | a whole number ≥ 1 | `1` |  | nested boxes, the spacing halved from each to the next |
| `centre` | three numbers [x, y, z] | `[0, 0, 0]` | L | centre of the boxes. Only with refined levels, for a star; outside cosmological runs |
| `boundary` | "radiative" or "periodic" | `"radiative"` |  | the outer edge: open, or repeating after points × spacing |
| `follow` | a whole number ≥ 1, or "mean" | – |  | the refined boxes follow this puncture or star, or the mean of all |
| `follow_from` | a whole number ≥ 0 | `1` |  | the first refined level that moves (1: every refined level). Only with `[grid] follow` |
| `chains` | a table | – |  | one box per puncture or star on the finer levels, each following it |
| `adaptive` | a table | – |  | adaptive refinement: the boxes of the finer levels are laid out anew from a criterion |

### `[grid.chains]`

One box per puncture or star on the finer levels, each following it.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `from` | a whole number ≥ 1 | required |  | levels from this one on hold one box per puncture or star (1: every refined level) |
| `points` | a whole number ≥ 9 of the form 4k + 1 | [grid] points |  | points per side of those boxes |
| `common_points` | a whole number ≥ 9 of the form 4k + 1 | [grid] points |  | points per side of the last single box above the chains (from ≥ 2) |

### `[grid.adaptive]`

Adaptive refinement: the boxes of the finer levels are laid out anew from a criterion.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `every` | a whole number ≥ 1 | `4` |  | coarse steps between two regrids |
| `criterion` | "chi_gradient", "lapse_gradient", "chi_second", "lapse_second" or "none" | `"chi_gradient"` |  | what tags a point |
| `threshold` | a number > 0 | `0.02` |  | a point whose undivided difference exceeds this needs the next finer level. Only without `criterion` = `"none"` |
| `from` | a whole number ≥ 1 | [grid.chains] from, else 1 |  | the coarsest level rebuilt |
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
| `solver` | "finite-difference" or "spectral" | "spectral" for one or two such holes, else "finite-difference" |  | how the constraint of holes with momentum or spin is solved |
| `n_a` | a whole number from 4 to 64 | `40` |  | spectral: collocation points in A |
| `n_b` | a whole number from 4 to 64 | `40` |  | spectral: collocation points in B |
| `n_phi` | a whole number from 1 to 64 | `16` |  | spectral: collocation points in φ |

### `[[initial_data.puncture]]`

The black holes, one table each.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `mass` | a number > 0 | required | L | the bare mass |
| `position` | three numbers [x, y, z] | `[0, 0, 0]` | L | its place at the start; needed with two or more bodies |
| `momentum` | three numbers [x, y, z] | `[0, 0, 0]` | L | the Bowen–York momentum |
| `spin` | three numbers [x, y, z] | `[0, 0, 0]` | L² | the Bowen–York spin, an angular momentum |

### `[initial_data]` with `kind = "tov"`

A TOV star.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `k` | a number > 0 | `100.0` |  | K of p = K ρ^Γ. Only with `[fluid] eos` = `"polytrope"` |
| `gamma` | a number > 1 | `2.0` |  | Γ of p = K ρ^Γ. Only with `[fluid] eos` = `"polytrope"` |
| `rho_c` | a number > 0 | required | L⁻² | the central rest-mass density |
| `pressure_factor` | a number > 0.5 and < 1.5 | `1.0` |  | the initial pressure times this |
| `radial_velocity` | a number > -0.5 and < 0.5 | `0.0` | c | a radial velocity a·r/R inside the star, a at its surface |

### `[initial_data]` with `kind = "stars"`

Moving TOV stars, superposed.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `gamma` | a number > 1 | `2.0` |  | Γ of p = K ρ^Γ. Only with `[fluid] eos` = `"polytrope"` |
| `star` | a list of tables ([[…]]) | required |  | the stars, one table each |

### `[[initial_data.star]]`

The stars, one table each.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `k` | a number > 0 | `100.0` |  | K of p = K ρ^Γ. Only with `[fluid] eos` = `"polytrope"` |
| `rho_c` | a number > 0 | required | L⁻² | the central rest-mass density |
| `position` | three numbers [x, y, z] | `[0, 0, 0]` | L | its place at the start; needed with two or more bodies |
| `velocity` | three numbers [x, y, z] | `[0, 0, 0]` | c | its velocity, below 0.9 of light's |

### `[initial_data]` with `kind = "xcts"`

Extended conformal thin sandwich: black holes or a star.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `puncture` | a list of tables ([[…]]) | – |  | black holes, one table each |
| `star` | a table | – |  | or a star at the centre |
| `omega` | three numbers [x, y, z] | `[0, 0, 0]` | 1/L | angular velocity of the frame: the shift becomes Ω × r far away |
| `lapse_at_puncture` | a number from 0 to 1 | `0.0` |  | the lapse at the punctures. Only without `[initial_data] star`; without `[gauge] initial` = `"one"` or `"pre-collapsed"` |
| `tolerance` | a number > 0 and < 0.001 | `1e-10` |  | Newton's method ends when the largest update is below this |

`[[initial_data.puncture]]`: as above.

### `[initial_data.star]`

Or a star at the centre.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `k` | a number > 0 | `100.0` |  | K of p = K ρ^Γ. Only with `[fluid] eos` = `"polytrope"` |
| `gamma` | a number > 1 | `2.0` |  | Γ of p = K ρ^Γ. Only with `[fluid] eos` = `"polytrope"` |
| `rho_c` | a number > 0 | required | L⁻² | the central rest-mass density |

### `[initial_data]` with `kind = "lorene"`

A binary neutron star imported from LORENE.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `file` | a string | required |  | the values of lorene-export |
| `star_centre` | a list of tables ([[…]]) | – |  | the two stars' centres, for boxes that follow them |

### `[[initial_data.star_centre]]`

The two stars' centres, for boxes that follow them.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `position` | three numbers [x, y, z] | `[0, 0, 0]` | L | the centre of a star |

### `[initial_data]` with `kind = "boson_star"`

Boson stars of a complex scalar field: solved, boosted and superposed.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `potential` | "mini", "self-interacting" or "solitonic" | `"mini"` |  | V(\|φ\|²): \|φ\|², with ½λ\|φ\|⁴ added, or \|φ\|²(1 − 2\|φ\|²/σ₀²)² |
| `lambda` | a number | required |  | λ of the self-interacting potential. Only with `potential` = `"self-interacting"` |
| `sigma0` | a number > 0 | required |  | σ₀ of the solitonic potential. Only with `potential` = `"solitonic"` |
| `superposition` | "adjusted" or "plain" | "adjusted" for two stars, else "plain" |  | how two stars are put together ("adjusted": Helfer et al. 2021, eq. 45) |
| `dr` | a number > 0 and ≤ 0.05 | `0.001` |  | radial step of the equilibrium solve |
| `star` | a list of tables ([[…]]) | required |  | the stars, one table each |

### `[[initial_data.star]]`

The stars, one table each.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `central_amplitude` | a number > 0 | required |  | A(0) of φ = A(r) e^{i(ωt + phase)} |
| `position` | three numbers [x, y, z] | `[0, 0, 0]` | L | its place at the start; needed with two or more bodies |
| `velocity` | three numbers [x, y, z] | `[0, 0, 0]` | c | its velocity, below 0.9 of light's |
| `phase` | a number | `0.0` |  | the phase of the field at the start |

### `[initial_data]` with `kind = "proca_star"`

Proca stars of a complex massive vector field: solved, boosted and superposed.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `kappa` | a number ≥ 0 | `1.0` |  | damping rate of the Gauss constraint |
| `dr` | a number > 0 and ≤ 0.05 | `0.001` |  | radial step of the equilibrium solve |
| `star` | a list of tables ([[…]]) | required |  | the stars, one table each |

### `[[initial_data.star]]`

The stars, one table each.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `frequency` | a number > 0.8 and < 1 | – |  | ω, on the branch from the Newtonian limit |
| `central_potential` | a number > 0 | – |  | ... or \|Φ\| at the centre |
| `position` | three numbers [x, y, z] | `[0, 0, 0]` | L | its place at the start; needed with two or more bodies |
| `velocity` | three numbers [x, y, z] | `[0, 0, 0]` | c | its velocity, below 0.9 of light's |
| `phase` | a number | `0.0` |  | the phase of the field at the start |

### `[initial_data]` with `kind = "fuka_hole"`

A single black hole imported from FUKA (evaluated by fuka-export), its inside filled smoothly.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `file` | a string | required |  | the values of fuka-export (at the points of roemer fuka-points) |
| `horizon_radius` | a number > 0 | required | L | the coordinate radius of FUKA's excision sphere, the apparent horizon |
| `mass` | a number > 0 | not checked | L | the Christodoulou mass the file must have |
| `spin` | a number > -1 and < 1 | not checked |  | the dimensionless spin the file must have |
| `filling_order` | a whole number from 2 to 7 | `6` |  | derivatives of the filling inside that are the data's at the horizon |

### `[initial_data]` with `kind = "fuka"`

A binary neutron star imported from FUKA (evaluated by fuka-export), checked against the evolution's equation of state.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `file` | a string | required |  | the values of fuka-export (at the points of roemer fuka-points) |
| `star_centre` | a list of tables ([[…]]) | – |  | the two stars' centres, as fuka-export --centres prints them |
| `gamma` | a number > 1 and < 3 | – |  | Γ of a single polytrope, evolved as a Γ-law gas; needed without [fluid] eos. Only with `[fluid] eos` = `"polytrope"` |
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
| `seed` | a whole number ≥ 0 | `1` |  | the realization; each mode is drawn from the seed and its wave vector |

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

### `[gauge]`

The gauge and the initial gauge.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `lapse` | "1+log", "harmonic" or "frozen" | `"1+log"` |  | the slicing condition. Only without `[evolution] cowling` = `true` |
| `shift` | "gamma-driver", "harmonic" or "frozen" | `"gamma-driver"` |  | the shift condition. Only without `[evolution] cowling` = `true` |
| `eta` | a number | `2.0` | 1/L | damping of the Gamma driver. Only with `[gauge] shift` = `"gamma-driver"`; without `[evolution] cowling` = `true` |
| `initial` | "one", "pre-collapsed" or "from-data" | "from-data" for data that have a lapse and shift, else "one" |  | the lapse at the start, with zero shift; or the data's own lapse and shift (xcts, lorene, fuka, fuka_hole). Only without `[initial_data] kind` = `"tov"` or `"stars"` or `"boson_star"` or `"proca_star"` |

### `[evolution]`

Time, Courant factor, dissipation, the formulation and its damping.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `t_end` | a number > 0 | required | L | the run ends here |
| `courant` | a number > 0 and ≤ 0.5 | `0.25` |  | time step / spacing, both of the coarsest level |
| `dissipation` | a number from 0 to 1 | `0.1` |  | the Kreiss–Oliger factor of the dissipation. Only without `[evolution] cowling` = `true` |
| `dissipation_shift_weight` | a number from 0 to 10, or "8/3" | `0.0` |  | adds this times \|βⁱ\| to the dissipation along xⁱ (0: off). Only without `[evolution] cowling` = `true` |
| `cowling` | true or false | `false` |  | stars: the spacetime stays fixed, only the fluid evolves. Only with a fluid |
| `formulation` | "z4c", "ccz4", "z4cc" or "bssn" | `"z4c"` |  | the form of Einstein's equations. Only without `[evolution] cowling` = `true` |
| `damping` | a table | – |  | the constraint damping of the Z4 formulations. Only without `[evolution] cowling` = `true` |
| `impose_algebraic_constraints` | true or false | `false` |  | det γ̃ = 1 and tr Ã = 0 after every step. Only without `[evolution] cowling` = `true` |
| `ricci_gamma` | "evolved" or "from-metric" | `"evolved"` |  | which Γ stands without a derivative in the conformal Ricci tensor ("from-metric": as published). Only with `[evolution] formulation` = `"z4c"`; without `[evolution] cowling` = `true` |
| `dissipation_weight` | "one" or "sqrt-chi" | `"one"` |  | "sqrt-chi": the dissipation times √χ at each point. Only with `[evolution] dissipation` other than 0 or with `[evolution] dissipation_shift_weight` other than 0 or with `[evolution] cowling` = `true`; without `[evolution] cowling` = `true` |
| `outer_edge` | "interior-rate" or "sommerfeld" | `"interior-rate"` |  | the condition at an open box's outer edge: the Sommerfeld condition with the interior's own rate of change, or alone. Only without `[grid] boundary` = `"periodic"`; without `[evolution] cowling` = `true` |
| `join_order` | a whole number from 4 to 6 | `4` |  | runs without a fluid: points per axis of the interpolation by which a finer box takes its edge from its parent, 4 or 6. Only with `[grid] levels` above 1 |

### `[evolution.damping]`

The constraint damping of the Z4 formulations.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `kappa1` | a number | `0.02` | 1/L | κ₁ of the constraint damping. Only without `[evolution] formulation` = `"bssn"` |
| `kappa2` | a number | `0.0` |  | κ₂ of the constraint damping. Only without `[evolution] formulation` = `"bssn"` |
| `divide_by_lapse` | true or false | `false` |  | κ₁/α in the place of κ₁. Only without `[evolution] formulation` = `"bssn"`; with `kappa1` other than 0 |

### `[device]`

Where the run is computed (not part of the checkpoint identity).

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `kind` | "cpu" or "gpu" | `"cpu"` |  | where the run is computed |
| `ram_expansion` | "auto" or false | `false` |  | stars on refinement trees: the work arrays pooled, and the coarse boxes in host memory when the tree does not fit the card. Only with `[device] kind` = `"gpu"` |
| `memory_budget_gb` | a number > 0 | – | GB | the card's memory to plan the tree for, in place of its free memory less 1 GB. Only with `[device] ram_expansion` = `"auto"` |
| `gpus` | a whole number, "all" or a list of whole numbers | `1` |  | how many cards, "all" of them, or a list of their numbers. Only with `[device] kind` = `"gpu"` |
| `block_points` | a whole number ≥ 8 | chosen for the cards |  | about how many points per side a block of a box has on several cards. Only with `[device] kind` = `"gpu"` |
| `computers` | a list of strings | – |  | black holes and Maxwell fields: another computer whose cards take part, as ["192.168.1.2:4040"], where `roemer assist` listens. Only with `[device] kind` = `"gpu"` |
| `machine` | a string or a table | measured |  | numbers of the cards and connections given in place of measured ones: a file, or tables. Only with `[device] kind` = `"gpu"` |

### `[device.machine]`

Numbers of the cards and connections given in place of measured ones: a file, or tables.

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

What a completed run keeps of its checkpoints (not part of the checkpoint identity).

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `keep_last` | true or false | `false` |  | a completed run keeps a checkpoint at t_end, which a run file with a later t_end continues (`roemer run --from`) |

### `[fluid]`

The fluid's numerics and equation of state.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `eos` | "polytrope", "sly", "apr4", "fps", "wff1", "eng", "mpa1", "ms1", "ms1b", "h4", "alf2" or "gamma2", or a table | `"polytrope"` |  | the equation of state: the polytrope of k and gamma, a named one, or a table [fluid.eos] |
| `gamma_th` | a number > 1 and < 3 | `1.75` |  | Γ of the thermal part of a piecewise-polytropic equation of state. Only without `[fluid] eos` = `"polytrope"`; without `[fluid.eos] kind` = `"tabulated"` |
| `reconstruction` | "mc", "wenoz", "ppm" or "mp5" | `"mc"` |  | reconstruction at the cell faces |
| `riemann` | "hlle" or "hllc" | `"hlle"` |  | the Riemann solver (with a magnetic field "hlle" only) |
| `positivity` | true or false | `false` |  | the positivity-preserving flux limiter of the rest-mass density |
| `prolongation` | "mc" or "minmod" | `"mc"` |  | refined grids: how a box's ghost cells come from its parent. Only with refined levels, for a star |
| `excision_lapse` | a number ≥ 0 and < 1 | `0.2` |  | inside an apparent horizon the fluid is held at the atmosphere where the lapse is below this (0: off) |
| `atmosphere` | a table | – |  | how the atmosphere is held |
| `mhd` | true or false | `false` |  | the magnetic field (ideal GRMHD) |
| `a_b` | a number | – |  | the initial field by its amplitude A_b. Only with `[fluid] mhd` = `true` |
| `b_max` | a number ≥ 0 | – | 1/L | ... or by its largest \|B\|. Only with `[fluid] mhd` = `true` |
| `e_mag` | a number ≥ 0 | – | L | ... or by its energy. Only with `[fluid] mhd` = `true` |
| `p_cut` | a number ≥ 0 and < 1 | `0.04` |  | P_cut of the initial field / the star's central pressure. Only with `[fluid] mhd` = `true`; with `[fluid] a_b` or `[fluid] b_max` or `[fluid] e_mag` |
| `n_s` | a number ≥ 1 | `2.0` |  | the exponent of A_φ ∝ max(P − P_cut, 0)^n_s. Only with `[fluid] mhd` = `true`; with `[fluid] a_b` or `[fluid] b_max` or `[fluid] e_mag` |
| `xi` | a number ≥ 0 | 1.5 / the coarsest time step | 1/L | damping of the generalised Lorenz gauge. Only with `[fluid] mhd` = `true` |
| `w_max` | a number > 1, or 0 | `10.0` |  | cap of the Lorentz factor after the recovery (0: none). Only with `[fluid] mhd` = `true` |
| `p_limits` | true or false | `true` |  | the limits of the pressure after the recovery. Only with `[fluid] mhd` = `true` |
| `a_outer` | "extrapolate", "gradient" or "fixed" | `"extrapolate"` |  | the vector potential in the outermost ghost cells. Only with `[fluid] mhd` = `true` |

### `[fluid.eos]`

The equation of state: the polytrope of k and gamma, a named one, or a table [fluid.eos].

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `kind` | "piecewise" or "tabulated" | required |  | pieces of your own, or a table (a named equation of state stands in [fluid] eos itself) |
| `k0` | a number | required |  | K of the first piece. Only with `kind` = `"piecewise"` |
| `gammas` | a list of numbers | required |  | Γ of each piece. Only with `kind` = `"piecewise"` |
| `densities` | a list of numbers | – | L⁻² | the densities between the pieces. Only with `kind` = `"piecewise"` |
| `table` | a string | required |  | a stellarcollapse.org table (HDF5). Only with `kind` = `"tabulated"` |
| `cold_temperature` | a number > 0 | `0.01` | MeV | the stars' temperature. Only with `kind` = `"tabulated"` |
| `atm_temperature` | a number > 0 | `0.01` | MeV | the atmosphere's temperature. Only with `kind` = `"tabulated"` |
| `atm_ye` | a number | β-equilibrium at its density |  | the atmosphere's electron fraction. Only with `kind` = `"tabulated"` |

### `[fluid.atmosphere]`

How the atmosphere is held.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `rho_atm` | a number > 0 | `1e-10` | L⁻² | the atmosphere's density |
| `threshold` | a number ≥ 1 | `100.0` |  | a cell with D at or below this × rho_atm is reset |
| `reset_below` | a number > 0 | 1e4 rho_atm | L⁻² | failed recoveries below this density become atmosphere |
| `cold_below` | a number > 0 | 1e6 rho_atm | L⁻² | failed recoveries below this density take the cold recovery |
| `pressure_floor` | a number > 0 | `1e-16` | L⁻² | the lowest pressure of the recovery |
| `profile` | a table | – |  | a floor that falls off as (r0/r)^power beyond r0 |
| `failed_recovery` | "keep_density" or "atmosphere" | "keep_density"; with a magnetic field "atmosphere" |  | what a failed recovery below reset_below keeps |
| `rho_floor` | a number > 0, or "table" | – | L⁻² | the profile never falls below this density, or the table's lowest. Only with `[fluid.atmosphere] profile` |
| `temperature_power` | a number > 0 | – |  | with a table: the atmosphere's temperature falls as (r0/r)^this beyond r0. Only with `[fluid.atmosphere] profile` |

### `[fluid.atmosphere.profile]`

A floor that falls off as (r0/r)^power beyond r0.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `r0` | a number > 0 | required | L | where the fall begins |
| `power` | a number ≥ 0 | required |  | its power |

### `[[observe]]`

The observers ([[observe]]).

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `kind` | a string | required |  | what is measured |
| `every` | a number > 0 | `1.0` | L | the time between two outputs |

### `[[observe]]` with `kind = "constraints"`

Hamiltonian and momentum constraints (RMS).

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `level` | a whole number ≥ 0 | the finest |  | the level that is read (1: the coarsest) |
| `r_in` | a number | `0.0` | L | inner radius of the shell |
| `r_out` | a number, or inf | 0.8 × the level's half-width | L | its outer radius |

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
| `puncture` | a whole number ≥ 0 | about the centre; the common horizon of several holes |  | the search is about this puncture, as it moves |
| `r0` | a number | `1.0` | L | the first search starts at 1.3 × this radius |
| `l_max` | a whole number ≥ 0 | 6; in runs of a fluid 4 |  | the highest l of the surface |
| `max_separation` | a number, or inf | 3 × their total mass | L | a common horizon is searched once the holes are closer than this. Only for the common horizon of two or more black holes (without `puncture`) |
| `retry_shrink` | a number | – |  | a failed search for it is repeated once the separation has fallen by this factor. Only for the common horizon of two or more black holes (without `puncture`) |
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
| `placement` | "mass", "lattice" or "positions" | by which of count, points and positions is given |  | how the tracers are placed: by rest mass, on a lattice, or where you say |
| `count` | a whole number ≥ 1 | – |  | how many tracers, placed by rest mass. Only for a placement `"mass"` |
| `rho_min` | a number | 100 rho_atm by mass, none on a lattice | L⁻² | only where the density is above this. Only for a placement `"mass"` or `"lattice"` |
| `box_min` | three numbers [x, y, z] | – | L | a corner of the lattice. Only for a placement `"lattice"` |
| `box_max` | three numbers [x, y, z] | – | L | the opposite corner. Only for a placement `"lattice"` |
| `points` | a whole number or three [nx, ny, nz] | – |  | points of the lattice, along every axis or along each. Only for a placement `"lattice"` |
| `positions` | a list of [x, y, z] | – | L | the tracers' places. Only for a placement `"positions"` |
| `integrate_every` | a whole number ≥ 1 | `1` |  | coarse steps between two moves of the tracers |
| `unbound` | "bernoulli" or "geodesic" | `"bernoulli"` |  | when a tracer counts as unbound: −h u_t > 1 or −u_t > 1 |

### `[[observe]]` with `kind = "magnetic"`

The magnetic field: E_mag, div B, max |B| ([fluid] mhd = true).

No keys of its own.

### `[[observe]]` with `kind = "noether"`

The Noether charge of the complex scalar field (N, max |φ|) or the Proca field (Q, max |Φ|).

No keys of its own.

### `[[observe]]` with `kind = "neutrinos"`

The neutrino luminosities, number rates and mean energies.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `radii` | a list of numbers | 0.8 × the coarsest half-width | L | m1: radii of the spheres, inside the coarsest level |
| `n_theta` | a whole number ≥ 0 | `16` |  | m1: rings of a sphere, 2 n_theta points on each |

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
| `scheme` | "leakage", "m1" or "none" | required |  | leakage, the two-moment transport (M1), or no neutrinos |
| `processes` | a list of "beta", "pair", "plasmon" or "bremsstrahlung" | all four |  | the reactions counted. Only with `scheme` = `"leakage"` or `"m1"` |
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

### `[cosmology]`

The cosmological lapse and time step (optional).

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `mu_l` | a number ≥ 0 | `4.0` |  | μ_L of the lapse ∂_τα = ℋ_ref α − μ_L a_ref α (K − K_ref) |
| `hubble_courant` | a number > 0 | `0.01` |  | C_H of Δτ = min(C_CFL Δx, C_H/ℋ_ref) |
| `exterior` | "periodic" or "flrw" | `"periodic"` |  | "flrw": the box's outer three layers held at the exact background |

## The generalized harmonic formulation

With `[evolution] formulation = "gh"`.

### `[grid]`

The boxes.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `spacing` | a number > 0 | required | L | spacing of the coarsest level |
| `points` | a whole number from 11 to 100000 | required |  | points per side of every box; 4k + 1 with refined levels |
| `levels` | a whole number from 1 to 60 | `1` |  | nested boxes, the spacing halved from each to the next |
| `centre` | three numbers [x, y, z] | `[0, 0, 0]` | L | centre of the boxes |
| `boundary` | "radiative" or "fixed" | "fixed" for a black hole at rest, else "radiative" |  | the outer edge: outgoing waves, or its first values kept |
| `follow` | true or false | `false` |  | the refined boxes follow the black hole. Only with `[grid] levels` above 1; with `[initial_data] kind` = `"kerr_schild"` |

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
| `spin` | a number | `0.0` | L | the spin's length a, along z; below the mass |
| `position` | three numbers [x, y, z] | `[0, 0, 0]` | L | its place at the start; needed with two or more bodies |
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

### `[evolution]`

Time, Courant factor, dissipation and the system's own numbers.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `formulation` | "gh" | required |  | the form of Einstein's equations |
| `t_end` | a number > 0 | required | L | the run ends here |
| `courant` | a number > 0 and ≤ 0.75 | `0.25` |  | time step / spacing, both of the coarsest level |
| `dissipation` | a number ≥ 0 | `0.1` |  | the Kreiss–Oliger factor of the dissipation |
| `gh` | a table | – |  | constraint damping and gauge source |

### `[evolution.gh]`

Constraint damping and gauge source.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `gamma0` | a number ≥ 0 | `0.0` | 1/L | the constraint damping γ₀, about 1/M |
| `gauge_source` | "initial" or "harmonic" | `"initial"` |  | H_a: that of the data, kept, or zero |
| `mu_l` | a number | `0.0` | 1/L | μ_L of the damped-wave gauge (Lindblom & Szilágyi 2009) |
| `mu_s` | a number | `0.0` | 1/L | μ_S of the damped-wave gauge |
| `exponent` | a number | `0.5` |  | the power of det γ in μ_L's term. Only with `[evolution.gh] mu_l` other than 0 |
| `shift_term` | true or false | true with [excision] scheme = "copy", else false |  | a term against the growth of the shortest waves inside the horizon |

### `[excision]`

The sphere cut out inside the horizon; needed by a black hole.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `radius` | a number > 0 | required | L | radius of the excised sphere about the black hole |
| `from_horizon` | true or false | `false` |  | each horizon found sets the radius, to buffer × its mean radius, and the centre. Only with an `[[observe]]` of kind = `"horizon"` |
| `buffer` | a number > 0 and < 1 | `0.75` |  | the excised radius / the horizon's mean radius. Only with `[excision] from_horizon` = `true` |
| `scheme` | "copy" or "one_sided" | `"copy"` |  | copied time derivatives (Alcubierre & Brügmann 2001), or one-sided differences |

### `[device]`

Where the run is computed (on one card).

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `kind` | "cpu" or "gpu" | `"cpu"` |  | where the run is computed |
| `gpus` | a whole number, "all" or a list of whole numbers | `1` |  | how many cards, "all" of them, or a list of their numbers. Only with `[device] kind` = `"gpu"` |
| `block_points` | a whole number ≥ 8 | chosen for the cards |  | about how many points per side a block of a box has on several cards. Only with `[device] kind` = `"gpu"` |
| `computers` | a list of strings | – |  | black holes and Maxwell fields: another computer whose cards take part, as ["192.168.1.2:4040"], where `roemer assist` listens. Only with `[device] kind` = `"gpu"` |
| `machine` | a string or a table | measured |  | numbers of the cards and connections given in place of measured ones: a file, or tables. Only with `[device] kind` = `"gpu"` |

`[device.machine]`: as above.

### `[[observe]]`

The observers ([[observe]]).

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `kind` | a string | required |  | what is measured |
| `every` | a number > 0 | required | L | the time between two outputs |

### `[[observe]]` with `kind = "constraints"`

The constraints outside the horizon.

No keys of its own.

### `[[observe]]` with `kind = "horizon"`

The apparent horizon, on the finest box.

No keys of its own.

## Scalar–Gauss–Bonnet gravity

With `[evolution] formulation = "sgb"`.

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
| `spin` | a number | `0.0` | L | the spin's length a, along z; below the mass |

### `[evolution]`

Time, Courant factor, dissipation and the theory.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `formulation` | "sgb" | required |  | the equations |
| `t_end` | a number > 0 | required | L | the run ends here |
| `courant` | a number > 0 and ≤ 0.75 | `0.25` |  | time step / spacing, both of the coarsest level |
| `dissipation` | a number ≥ 0 | `0.5` |  | the Kreiss–Oliger factor of the dissipation |
| `sgb` | a table | required |  | the theory and its gauge |

### `[evolution.sgb]`

The theory and its gauge.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `lambda` | a number | required | L² | λ of the coupling β(φ) = λφ |
| `a_tilde` | a number ≥ 0 | `0.2` |  | Ã of the auxiliary metrics of the modified gauge |
| `a_hat` | a number ≥ 0 | `0.4` |  | Â of the auxiliary metrics |
| `kappa` | a number ≤ 0 | −1 / mass | 1/L | the constraint damping, 0 or negative |
| `shift_term` | true or false | `true` |  | a term against the growth of the shortest waves inside the horizon |

### `[excision]`

The sphere cut out inside the horizon, and where the coupling is switched off.

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `radius` | a number | required | L | radius of the excised sphere, between the ring singularity and the horizon |
| `switch_off` | a list of numbers | required | L | the coupling falls to 0 between these two radii, both inside the horizon |

### `[device]`

Where the run is computed (on one card).

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `kind` | "cpu" or "gpu" | `"cpu"` |  | where the run is computed |
| `gpus` | a whole number, "all" or a list of whole numbers | `1` |  | how many cards, "all" of them, or a list of their numbers. Only with `[device] kind` = `"gpu"` |
| `block_points` | a whole number ≥ 8 | chosen for the cards |  | about how many points per side a block of a box has on several cards. Only with `[device] kind` = `"gpu"` |
| `computers` | a list of strings | – |  | black holes and Maxwell fields: another computer whose cards take part, as ["192.168.1.2:4040"], where `roemer assist` listens. Only with `[device] kind` = `"gpu"` |
| `machine` | a string or a table | measured |  | numbers of the cards and connections given in place of measured ones: a file, or tables. Only with `[device] kind` = `"gpu"` |

`[device.machine]`: as above.

### `[[observe]]`

The observers ([[observe]]).

| Key | Value | Default | Unit | |
|---|---|---|---|---|
| `kind` | a string | required |  | what is measured |
| `every` | a number > 0 | required | L | the time between two outputs |

### `[[observe]]` with `kind = "horizon"`

The scalar on the horizon, its area, masses and angular momentum.

No keys of its own.

### `[[observe]]` with `kind = "constraint"`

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
