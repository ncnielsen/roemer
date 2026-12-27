//! The visualisations' planes of a scalar–Gauss–Bonnet run hold the state: at t = 0 the initial data's φ and lapse, point for
//! point; later a scalar that has grown; and a run stopped and resumed writes the same files.

use crate::run::runner::RunOptions;
use super::*;

const TEXT: &str = r#"format = 4
defaults = "0.16"
system = "scalar_gauss_bonnet"
[grid]
spacing = 0.4
points = 33
levels = 2
[scalar_gauss_bonnet]
lambda = 0.01
switch_off = [1.4, 1.75]
[initial_data]
kind = "kerr_schild"
mass = 1.0
kerr_a = 0.5
[evolution]
t_end = 1.0
[[excision]]
body = 1
radius = 1.1
[[observe]]
kind = "fields"
name = "fields_1"
every = 0.5
fields = ["phi", "alpha"]
plane = "xz"
[[observe]]
kind = "fields"
name = "fields_2"
every = 1.0
plane = "xy"
precision = "single"
"#;

fn read(dir: &std::path::Path, file: &str, path: &str) -> Vec<f64> {
    let f = hdf5_pure::File::from_bytes(std::fs::read(dir.join(file)).unwrap()).unwrap();
    let d = f.dataset(path).unwrap();
    d.read_f64().or_else(|_| d.read_f32().map(|v| v.into_iter().map(f64::from).collect())).unwrap()
}

#[test]
fn the_planes_hold_the_scalar_and_the_lapse() {
    let rf = super::super::runfile::parse(TEXT).unwrap();
    assert_eq!(rf.observe.len(), 2);
    let e = super::super::runfile::parse(&TEXT.replace("fields = [\"phi\", \"alpha\"]", "fields = [\"chi\"]")).unwrap_err();
    assert!(e.contains("unknown field 'chi'"), "{e}");
    let dir = std::env::temp_dir().join(format!("sgb_fields_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    super::super::run::run(TEXT, "film", &dir, &[], None, &RunOptions::default(), &mut |_| {}).unwrap();
    let o = crate::run::output::RunOutput::read(&dir.join("film.h5")).unwrap();
    assert_eq!(o.series("fields_1").unwrap().rows.len(), 3, "t = 0, 0.5, 1");
    assert_eq!(o.series("fields_2").unwrap().rows.len(), 2);
    let blocks = &o.series("fields_1_blocks").unwrap().rows;
    assert_eq!(blocks.len(), 6, "two levels per output");
    // t = 0: the initial data, point for point, on the plane y = 0 of each level
    let tree = super::super::run::build(&rf).unwrap();
    for l in 0..2 {
        let g = &tree.levels[l][0].grid;
        let n = g.dims()[0];
        let k = (n - 1) / 2;
        let (phi, alpha) = (read(&dir, "film_fields_1/000000.h5", &format!("level{}_box1/phi", l + 1)), read(&dir, "film_fields_1/000000.h5", &format!("level{}_box1/alpha", l + 1)));
        assert_eq!(phi.len(), n * n);
        let (mut nan, mut checked) = (0, 0);
        for iz in 0..n {
            for ix in 0..n {
                let p = g.index(ix, k, iz);
                let (a, f) = (alpha[iz * n + ix], phi[iz * n + ix]);
                if !g.active(p) {
                    assert!(a.is_nan() && f.is_nan());
                    nan += 1;
                    continue;
                }
                let u = &g.raw()[p * super::super::grid::NF..];
                assert_eq!(f.to_bits(), u[PHI].to_bits());
                assert_eq!(a.to_bits(), lapse(&u[G..G + 10]).to_bits());
                checked += 1;
            }
        }
        assert!(checked > 500 && (l == 0 || nan > 0), "level {l}: {checked} points, {nan} excised");
    }
    // the scalar grows from zero
    let last = read(&dir, "film_fields_1/000002.h5", "level2_box1/phi");
    let top = last.iter().filter(|v| v.is_finite()).fold(0.0f64, |m, v| m.max(v.abs()));
    assert!(top > 1e-5, "the scalar after t = 1: {top}");
    // stopped half-way and resumed: the same files
    super::super::run::run(TEXT, "parts", &dir, &[], None, &RunOptions::default().stop_after_steps(Some(5)), &mut |_| {}).unwrap();
    super::super::run::run(TEXT, "parts", &dir, &[], None, &RunOptions::default(), &mut |_| {}).unwrap();
    for (a, b) in [("film_fields_1", "parts_fields_1"), ("film_fields_2", "parts_fields_2")] {
        for k in 0..3 {
            let (x, y) = (dir.join(a).join(format!("{k:06}.h5")), dir.join(b).join(format!("{k:06}.h5")));
            assert_eq!(x.exists(), y.exists(), "{x:?}");
            if x.exists() {
                assert_eq!(std::fs::read(&x).unwrap(), std::fs::read(&y).unwrap(), "{b} output {k} differs");
            }
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}
