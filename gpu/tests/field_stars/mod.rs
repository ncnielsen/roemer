//! Small run files of boson and Proca stars, for runs on several cards and on two computers.

/// GR28's boson-star file and GR31's Proca-star file (two levels of 21 points), and a boosted boson star whose chain boxes
/// follow it.
pub const BOSON: &str = r#"
format = 4
defaults = "0.16"
system = "complex_scalar"
[grid]
spacing = 0.8
points = 21
levels = 2
[complex_scalar]
potential = "mini"
[initial_data]
kind = "boson_star"
dr = 0.002
[[initial_data.star]]
central_amplitude = 0.07
position = [0.2, 0.0, 0.0]
velocity = [0.1, 0.0, 0.0]
[gauge]
eta = 2.0
[evolution]
t_end = 1.2
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "noether"
every = 0.4
[[observe]]
kind = "constraints"
every = 0.4
[[observe]]
kind = "adm"
every = 0.4
radius = 4.5
"#;

pub const PROCA: &str = r#"
format = 4
defaults = "0.16"
system = "proca"
[grid]
spacing = 0.8
points = 21
levels = 2
[initial_data]
kind = "proca_star"
dr = 0.002
[[initial_data.star]]
central_potential = 0.03
position = [0.2, 0.0, 0.0]
velocity = [0.1, 0.0, 0.0]
[gauge]
eta = 2.0
[evolution]
t_end = 1.2
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "noether"
every = 0.4
[[observe]]
kind = "constraints"
every = 0.4
"#;

pub const FOLLOWED: &str = r#"
format = 4
defaults = "0.16"
system = "complex_scalar"
[grid]
spacing = 1.0
points = 33
levels = 3
[grid.chains]
first_level = 3
points = 17
common_points = 33
[complex_scalar]
potential = "solitonic"
sigma0 = 0.2
[initial_data]
kind = "boson_star"
[[initial_data.star]]
central_amplitude = 0.17
position = [-2.0, 0.0, 0.0]
velocity = [0.6, 0.0, 0.0]
[gauge]
eta = 2.0
[evolution]
t_end = 6.0
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "noether"
every = 1.0
[[observe]]
kind = "track"
every = 1.0
[[observe]]
kind = "fields"
every = 3.0
fields = ["alpha", "phi_re"]
plane = "xy"
"#;

/// The Proca star, faster, on boxes that are laid anew around it after every second step: boxes do not follow a Proca star's centre.
pub const REGRIDDED: &str = r#"
format = 4
defaults = "0.16"
system = "proca"
[grid]
spacing = 0.8
points = 21
levels = 2
[grid.adaptive]
every_steps = 2
criterion = "lapse_gradient"
threshold = 0.06
[initial_data]
kind = "proca_star"
dr = 0.002
[[initial_data.star]]
central_potential = 0.1
position = [-1.0, 0.0, 0.0]
velocity = [0.7, 0.0, 0.0]
[gauge]
eta = 2.0
[evolution]
t_end = 1.2
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "noether"
every = 0.4
[[observe]]
kind = "constraints"
every = 0.4
"#;
