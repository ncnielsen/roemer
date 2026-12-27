//! The matter's complex field in the visualisations' planes (`phi_re`, `phi_im`, `abs_phi`): at t = 0 the boson stars' φ point
//! for point, NaN in a run without matter, and a run stopped and resumed writes the same files.

const TEXT: &str = r#"
format = 4
defaults = "0.16"
system = "complex_scalar"
[grid]
spacing = 1.2
points = 25
levels = 3
[grid.chains]
first_level = 3
points = 13
[complex_scalar]
potential = "mini"
[initial_data]
kind = "boson_star"
dr = 0.002
superposition = "plain"
[[initial_data.star]]
central_amplitude = 0.05
position = [-3.0, 0.0, 0.0]
[[initial_data.star]]
central_amplitude = 0.05
position = [3.0, 0.0, 0.0]
phase = 1.0
[gauge]
eta = 2.0
[evolution]
t_end = 1.2
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "fields"
every = 0.6
fields = ["phi_re", "phi_im", "abs_phi", "alpha"]
plane = "xy"
"#;

fn read(dir: &std::path::Path, file: &str, path: &str) -> Vec<f64> {
    let f = hdf5_pure::File::from_bytes(std::fs::read(dir.join(file)).unwrap()).unwrap();
    f.dataset(path).unwrap().read_f64().unwrap()
}

#[test]
fn the_planes_hold_the_matter_field() {
    use crate::spacetime::z4c::Z4C_FIELDS;
    let rf = crate::run::runfile::parse(TEXT).unwrap();
    let dir = std::env::temp_dir().join(format!("nr_fields_matter_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let opts = crate::run::runner::RunOptions::default();
    crate::run::runner::run_with(&rf, "bs", &dir.join("a"), &[], &opts, |_| {}).unwrap();
    let tree = crate::run::runner::build(&rf).unwrap();
    let (mut checked, mut phase) = (0, 0.0f64);
    for (l, level) in tree.levels.iter().enumerate() {
        for (i, node) in level.iter().enumerate() {
            let g = &node.grid;
            let n = g.n();
            let kz = ((0.0 - node.origin[2] - g.coord(0)) / g.h()).round() as usize;
            let name = |f: &str| format!("level{}_box{}/{f}", l + 1, i + 1);
            let (re, im, abs) = (read(&dir, "a/bs_fields/000000.h5", &name("phi_re")), read(&dir, "a/bs_fields/000000.h5", &name("phi_im")), read(&dir, "a/bs_fields/000000.h5", &name("abs_phi")));
            for iy in 0..n {
                for ix in 0..n {
                    let q = iy * n + ix;
                    let (r, m) = (g.get(ix, iy, kz, Z4C_FIELDS), g.get(ix, iy, kz, Z4C_FIELDS + 1));
                    assert_eq!((re[q].to_bits(), im[q].to_bits()), (r.to_bits(), m.to_bits()), "level {l} box {i} at {ix} {iy}");
                    assert_eq!(abs[q].to_bits(), (r * r + m * m).sqrt().to_bits());
                    phase = phase.max(m.abs());
                    checked += 1;
                }
            }
        }
    }
    assert!(checked > 1000 && phase > 1e-3, "{checked} points; the second star's phase shows in φ_I: {phase}");
    // stopped after three steps and resumed: the same files
    crate::run::runner::run_with(&rf, "bs", &dir.join("b"), &[], &opts.clone().stop_after_steps(Some(3)), |_| {}).unwrap();
    crate::run::runner::run_with(&rf, "bs", &dir.join("b"), &[], &opts, |_| {}).unwrap();
    for k in 0..3 {
        let f = format!("bs_fields/{k:06}.h5");
        assert_eq!(std::fs::read(dir.join("a").join(&f)).unwrap(), std::fs::read(dir.join("b").join(&f)).unwrap(), "output {k}");
    }
    // a run without matter writes NaN
    let flat = "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 1.2\npoints = 25\nlevels = 3\n[initial_data]\nkind = \"flat\"\n[gauge]\neta = 2.0\n[evolution]\nt_end = 0.6\n[evolution.damping]\nkappa1 = 0.02\n[[observe]]\nkind = \"fields\"\nevery = 0.6\nfields = [\"abs_phi\"]\nplane = \"xy\"\n";
    let rf = crate::run::runfile::parse(flat).unwrap();
    crate::run::runner::run_with(&rf, "flat", &dir.join("c"), &[], &opts, |_| {}).unwrap();
    assert!(read(&dir, "c/flat_fields/000000.h5", "level1_box1/abs_phi").iter().all(|v| v.is_nan()));
    let _ = std::fs::remove_dir_all(&dir);
}
