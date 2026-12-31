use super::*;
use crate::initial_data::lorene::write_points_in;
use crate::run::runfile::RunFile;
use crate::run::runner::{run, run_with, RunOptions};
use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

fn scratch(tag: &str) -> std::path::PathBuf {
    let dir = std::env::temp_dir().join(format!("nr-fuka-hole-{tag}-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// A run file on one grid of `points` points at `spacing`, with `id` more keys of `[initial_data]` and `rest`.
fn text(values: &Path, spacing: f64, points: usize, id: &str, rest: &str) -> String {
    format!("format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = {spacing}\npoints = {points}\n[initial_data]\nkind = \"fuka_hole\"\nfile = \"{}\"\nhorizon_radius = 0.779327\n{id}[gauge]\neta = 2.0\n[evolution.damping]\nkappa1 = 0.02\n{rest}", values.display())
}
const END: &str = "[evolution]\nt_end = 0.1\ncourant = 0.25\n[[observe]]\nkind = \"constraints\"\nevery = 0.05\nr_in = 1.2\nr_out = 1.5\n[[observe]]\nkind = \"horizon\"\nevery = 0.05\nr0 = 0.6\n";

fn parse(t: &str) -> crate::Result<RunFile> {
    crate::run::runfile::parse(t)
}

/// The synthetic hole's values at the points of `rf`, as `fuka-export` would write them.
fn made(dir: &Path, rf: &RunFile, spin: f64) -> RawHole {
    let p = dir.join("hole.points");
    write_points_in(&p, &HoleSpec::of(rf).unwrap().points(rf).unwrap(), km_per_unit()).unwrap();
    RawHole::synthetic(&p, spin).unwrap()
}

#[test]
fn values_outside_are_the_files_and_what_does_not_fit_is_refused() {
    let dir = scratch("read");
    let values = dir.join("hole.values");
    let rf = parse(&text(&values, 0.1, 33, "mass = 1.0\ndimensionless_spin = 0.3\n", END)).unwrap();
    let spec = HoleSpec::of(&rf).unwrap();
    let raw = made(&dir, &rf, 0.3);
    raw.write(&values).unwrap();
    let back = RawHole::read(&values).unwrap();
    assert!(back.arrays.iter().flatten().zip(raw.arrays.iter().flatten()).all(|(a, b)| a.to_bits() == b.to_bits()) && back.scalars == raw.scalars);
    let data = HoleData::load(&spec).unwrap();
    println!("{}", data.describe());
    // on the grid: outside the Z4c variables of the file's values to the bit, inside finite with positive lapse and chi
    let r = crate::run::runner::build(&rf).unwrap();
    let (g, mut inside) = (&r.levels[0][0].grid, 0);
    let st = g.raw().len() / 33usize.pow(3);
    for p in 0..33usize.pow(3) {
        use crate::spacetime::z4c::{Z_ALPHA, Z_AT, Z_BETA, Z_CHI, Z_KHAT};
        let row = &g.raw()[p * st..(p + 1) * st];
        assert_eq!(raw.point(p).map(|c| (c * 1e6).round()), g.point(p / 1089, (p / 33) % 33, p % 33).map(|c| (c * 1e6).round()));
        if raw.arrays[3][p] == 1.0 {
            let (g, k, a, b) = raw.adm(p);
            let z = crate::spacetime::z4c::from_adm(&g, &k);
            assert!(row[Z_CHI] == z.chi && row[Z_KHAT] == z.k_hat && row[Z_AT..Z_AT + 6] == z.a_t && row[Z_ALPHA] == a && row[Z_BETA..Z_BETA + 3] == b);
        } else {
            inside += 1;
            assert!(row.iter().all(|v| v.is_finite()) && row[Z_ALPHA] > 0.05 && row[Z_CHI] > 0.01, "{row:?}");
        }
    }
    assert!(inside > 1500);

    // the file
    let refused = |change: &dyn Fn(&mut RawHole), words: &str| {
        let mut r = raw.clone();
        change(&mut r);
        let e = HoleData::new(r, &spec).err().unwrap_or_else(|| panic!("not refused: {words}"));
        assert!(e.contains(words), "{words}: {e}");
    };
    let first_outside = 0;
    refused(&|r| r.scalars[15] = 20000.0, "single holes are read from FUKA 3");
    refused(&|r| r.scalars[15] = f64::NAN, "single holes are read from FUKA 3");
    refused(&|r| r.km_per_unit = 1.0, "km per unit");
    refused(&|r| r.km_per_unit = f64::NAN, "km per unit");
    refused(&|r| r.scalars[1] *= 1.1, "not a sphere");
    refused(&|r| (r.scalars[0], r.scalars[1]) = (0.7, 0.7), "horizon's radius is 0.7");
    refused(&|r| r.scalars[4] = 1.01, "Christodoulou mass is 1.01");
    refused(&|r| r.scalars[5] = f64::NAN, "dimensionless spin is NaN");
    refused(&|r| r.scalars[14] += 1.0, "the header says");
    refused(&|r| r.arrays[4][first_outside] = f64::NAN, "no usable values");
    refused(&|r| r.arrays[9][first_outside] = 0.1, "not conformally flat");
    refused(&|r| r.arrays[3][first_outside] = 0.0, "another place");
    refused(&|r| r.arrays[3][16 * 1089 + 16 * 33 + 16] = 1.0, "another place");
    refused(&|r| r.arrays[0].iter_mut().for_each(|x| *x += 0.5 * km_per_unit()), "spheres about the horizon");
    refused(&|r| for a in r.arrays.iter_mut() { a.truncate(33usize.pow(3)) }, "spheres about the horizon");
    refused(&|r| for p in 0..33usize.pow(3) { r.arrays[5][p] += 0.01 }, "the fit for the filling misses the data");
    let bytes = std::fs::read(&values).unwrap();
    for (change, words) in [
        (Box::new(|b: &mut Vec<u8>| b.truncate(b.len() - 8)) as Box<dyn Fn(&mut Vec<u8>)>, "truncated or damaged"),
        (Box::new(|b| b[7] = b'2'), "format NRFHOL02"),
        (Box::new(|b| b[..8].copy_from_slice(b"NRFVAL02")), "use kind = \"fuka\""),
        (Box::new(|b| b[..8].copy_from_slice(b"NRLVAL02")), "not a values file"),
        (Box::new(|b| b[8..16].fill(255)), "truncated or damaged"),
    ] {
        let (mut b, p) = (bytes.clone(), dir.join("bad.values"));
        change(&mut b);
        std::fs::write(&p, b).unwrap();
        let e = RawHole::read(&p).unwrap_err();
        assert!(e.contains(words), "{words}: {e}");
    }
    // the other reader names the kind; another grid than the values'
    let e = crate::initial_data::lorene::LoreneData::read(&values).unwrap_err().to_string();
    assert!(e.contains("fuka_hole"), "{e}");
    let e = crate::run::runner::build(&parse(&text(&values, 0.11, 33, "", END)).unwrap()).err().unwrap().to_string();
    assert!(e.contains("another grid"), "{e}");
    // the run file
    for (id, rest, words) in [
        ("filling_order = 9\n", END, "from 2 to 7"),
        ("dimensionless_spin = 1.5\n", END, "> -1 and < 1"),
        ("mass = -1.0\n", END, "a number > 0"),
        ("position = [1.0, 0.0, 0.0]\n", END, "unknown key 'position'"),
    ] {
        let e = parse(&text(&values, 0.1, 33, id, rest)).err().unwrap_or_else(|| panic!("not refused: {id}")).to_string();
        assert!(e.contains(words), "{words}: {e}");
    }
    let e = parse(&text(&values, 0.1, 33, "", END).replace("horizon_radius = 0.779327\n", "")).unwrap_err().to_string();
    assert!(e.contains("horizon_radius is required"), "{e}");
    for (from, to, words) in [
        ("points = 33\n", "points = 33\ncentre = [1.0, 0.0, 0.0]\n", "does not hold the hole at the origin"),
        ("points = 33\n", "points = 33\nlevels = 2\n[grid.adaptive]\nevery_steps = 4\n", "[grid.adaptive]"),
        ("points = 33\n", "points = 33\n[boundary]\nkind = \"periodic\"\n", "periodic"),
    ] {
        let rf = parse(&text(&values, 0.1, 33, "", END).replace(from, to)).unwrap();
        let e = HoleSpec::of(&rf).unwrap().points(&rf).unwrap_err();
        assert!(e.contains(words), "{words}: {e}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// The largest error of the filling over the first `depth` inside the horizon, per group of fields, for fields known on both sides.
fn error_inside(f: &Filling, truth: impl Fn([f64; 3]) -> [f64; N_FIELDS], r_h: f64, depth: f64) -> f64 {
    let mut e = 0.0f64;
    for (n, _) in directions() {
        for i in 0..=4 {
            let x = n.map(|c| c * (r_h - depth * i as f64 / 4.0));
            e = f.at(x).iter().zip(truth(x)).fold(e, |e, (a, b)| e.max((a - b).abs()));
        }
    }
    e
}

/// The filling against fields known inside too, at 3 cells of 0.024 and of 0.012: a spinning trumpet, and fields of every l (point
/// sources off the centre). The error falls with the order N + 1, and outside the fit is the data.
#[test]
fn the_filling_goes_on_as_the_solution_does() {
    let trumpet_at = |x: [f64; 3]| fields_of(&trumpet(x, 0.84));
    let off_centre = |x: [f64; 3]| -> [f64; N_FIELDS] {
        std::array::from_fn(|q| {
            let (s, c) = (0.7 * q as f64).sin_cos();
            let a = [0.1 * c, 0.1 * s, 0.05];
            1.0 / ((x[0] - a[0]).powi(2) + (x[1] - a[1]).powi(2) + (x[2] - a[2]).powi(2)).sqrt()
        })
    };
    let (r_h, d) = (TRUMPET_HORIZON, 0.036);
    let pts = shell_points(r_h);
    for (name, truth, most) in [("spinning trumpet", &trumpet_at as &dyn Fn([f64; 3]) -> [f64; N_FIELDS], 2e-6), ("off-centre sources", &off_centre, 2e-6)] {
        for order in [2, 3, 5, 6] {
            let f = Filling::new(r_h, order, |i| truth(pts[i]));
            let (e, e2) = (error_inside(&f, truth, r_h, d), error_inside(&f, truth, r_h, 2.0 * d));
            let rate = (e2 / e).log2();
            println!("{name}, order {order}: error {e:.2e} within {d} inside, {e2:.2e} within {}: rate {rate:.2}", 2.0 * d);
            // (order 6 is at the fit's own error here)
            assert!(order == 6 || (rate - (order + 1) as f64).abs() < 0.6, "{name}, order {order}: rate {rate}");
            if order == 5 {
                assert!(e < most, "{name}: {e}");
                let miss = f.fitted([0.6, 0.5, 0.4]).iter().zip(truth([0.6, 0.5, 0.4])).fold(0.0f64, |m, (a, b)| m.max((a - b).abs()));
                assert!(miss < 1e-7, "{name}: the fit misses by {miss:.1e} outside");
            }
        }
    }
    // the centre: one value, whatever the direction it is approached from
    let f = Filling::new(r_h, 5, |i| trumpet_at(pts[i]));
    let c = f.at([0.0; 3]);
    for x in [[1e-9, 0.0, 0.0], [0.0, -1e-9, 0.0], [0.0, 0.0, 1e-9]] {
        assert!(f.at(x).iter().zip(c).all(|(a, b)| (a - b).abs() < 1e-7));
    }
    println!("at the centre: lapse {:.3}, chi {:.4}", c[0].exp(), c[4].exp());
}

/// The constraints outside the horizon, of the trumpet (an exact solution) with its inside filled against the same grid with the true
/// inside: the same bits where no stencil reaches in; where one does, a difference that is smaller than the
/// scheme's own error for the default filling, and larger for order 3. (At h = 0.02: 7.1e-7 of 3.4e-6, and 4.2e-4.)
#[test]
fn constraints_outside_are_those_of_the_true_data() {
    let km = km_per_unit();
    let pts = shell_points(TRUMPET_HORIZON);
    let mut worst = Vec::new();
    for order in [3, 6] {
        let filling = Filling::new(TRUMPET_HORIZON, order, |i| fields_of(&trumpet(pts[i], 0.0)));
        let mut e = Vec::new();
        for (h, n) in [(0.08, 34), (0.04, 60)] {
            let radius = |x: [f64; 3]| x.iter().map(|c| c * c).sum::<f64>().sqrt();
            let fields = |fill: bool| {
                let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
                g.fill_from_adm(|x| if fill && radius(x) < TRUMPET_HORIZON { adm_of(&filling.at(x)) } else { trumpet(x.map(|c| c * km / km), 0.0) });
                let points: Vec<f64> = (0..n * n * n).map(|p| radius(g.point(p / (n * n), (p / n) % n, p % n))).collect();
                (g.constraint_fields(None), points)
            };
            let (((ha, ma), r), ((hb, mb), _)) = (fields(true), fields(false));
            let (mut beyond, mut near, mut scale) = (0, 0.0f64, 0.0f64);
            for p in (0..n * n * n).filter(|&p| ha[p].is_finite() && r[p] >= TRUMPET_HORIZON) {
                if r[p] > TRUMPET_HORIZON + 8f64.sqrt() * h {
                    assert!(ha[p].to_bits() == hb[p].to_bits() && ma[p].to_bits() == mb[p].to_bits(), "at r = {}", r[p]);
                    beyond += 1;
                } else {
                    near = near.max((ha[p] - hb[p]).abs()).max((ma[p] - mb[p]).abs());
                    scale = scale.max(hb[p].abs()).max(mb[p].abs());
                }
            }
            println!("order {order}, h = {h}: the same bits at {beyond} points; next to the horizon the constraints are at most {scale:.2e} with the true inside, and the filling changes them by {near:.2e}");
            assert!(beyond > 1000);
            e.push((near, scale));
        }
        worst.push(((e[0].0 / e[1].0).log2(), e));
    }
    println!("rates: order 3 {:.2}, order 6 {:.2}", worst[0].0, worst[1].0);
    assert!(worst[1].0 > 3.8 && worst[1].1.iter().all(|(near, scale)| near < scale) && worst[0].1.iter().all(|(near, scale)| near > scale));
}

/// Two levels, the spinning hole: a short run goes through and its horizon is that of the data; stopped and resumed it gives
/// the same bits; a resume with other values at the same path is refused. The three initial gauges.
#[test]
fn a_run_goes_through_and_resumes_bit_for_bit() {
    let dir = scratch("run");
    let values = dir.join("hole.values");
    let t = text(&values, 0.2, 33, "", END).replace("points = 33\n", "points = 33\nlevels = 2\n");
    let rf = parse(&t).unwrap();
    let raw = made(&dir, &rf, 0.3);
    raw.write(&values).unwrap();
    let read = |d: &Path| crate::run::output::RunOutput::read(&d.join("hole.h5")).unwrap();
    let (a, b) = (dir.join("straight"), dir.join("resumed"));
    run(&rf, "hole", &a, &[], |_| {}).unwrap();
    run_with(&rf, "hole", &b, &[], &RunOptions::default().stop_after_steps(Some(1)).checkpoint_minutes(1e9), |_| {}).unwrap();
    let mut other = raw.clone();
    other.scalars[7] = 1.5;
    other.write(&values).unwrap();
    let e = run(&rf, "hole", &b, &[], |_| {}).unwrap_err().to_string();
    assert!(e.contains("holds something else"), "{e}");
    raw.write(&values).unwrap();
    run(&rf, "hole", &b, &[], |_| {}).unwrap();
    let (oa, ob) = (read(&a), read(&b));
    for s in ["constraints", "horizon"] {
        let (x, y) = (&oa.series(s).unwrap().rows, &ob.series(s).unwrap().rows);
        println!("{s}: {x:?}");
        assert!(x.len() == 3 && x.len() == y.len() && x.iter().flatten().zip(y.iter().flatten()).all(|(x, y)| x.to_bits() == y.to_bits()), "{s}: resumed differs");
    }
    let h = &oa.series("horizon").unwrap().rows;
    assert!(h.iter().all(|r| (r[1] - 1.0).abs() < 0.02), "the irreducible mass: {h:?}");
    for (gauge, lapse) in [("one", 1.0), ("pre_collapsed", trumpet([1.6, 0.0, 0.0], 0.0).0[0].powf(-0.5))] {
        let rf = parse(&t.replace("[gauge]\n", &format!("[gauge]\ninitial = \"{gauge}\"\n"))).unwrap();
        let r = crate::run::runner::build(&rf).unwrap();
        let g = &r.levels[0][0].grid;
        let row = &g.raw()[(24 * 33 * 33 + 16 * 33 + 16) * (g.raw().len() / 33usize.pow(3))..];
        assert!((row[crate::spacetime::z4c::Z_ALPHA] - lapse).abs() < 1e-12 && row[crate::spacetime::z4c::Z_BETA] == 0.0, "{gauge}");
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// A measurement (minutes): the same hole with fillings of order 3 and 6 evolved to t = 1 at two spacings; how far lapse, constraints and
/// the horizon's mass differ outside. `cargo test --release -p roemer-core --lib two_fillings -- --ignored --nocapture`
#[test]
#[ignore = "a measurement"]
fn two_fillings_evolved() {
    let pts = shell_points(TRUMPET_HORIZON);
    for (h, n) in [(0.12, 41), (0.06, 81)] {
        let grids: Vec<Z4cGrid> = [3, 6]
            .iter()
            .map(|&order| {
                let f = Filling::new(TRUMPET_HORIZON, order, |i| fields_of(&trumpet(pts[i], 0.0)));
                let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
                g.fill_from_adm(|x| if x.iter().map(|c| c * c).sum::<f64>().sqrt() < TRUMPET_HORIZON { adm_of(&f.at(x)) } else { trumpet(x, 0.0) });
                let mut r = RefinedTree::new(vec![vec![(g, [0.0; 3])]]).unwrap();
                for _ in 0..(1.0 / (0.25 * h)).round() as usize {
                    r.step(0.25 * h, &crate::spacetime::z4c::Z4cParams::default(), 0.1);
                }
                r.levels.remove(0).remove(0).grid
            })
            .collect();
        let st = grids[0].raw().len() / n.pow(3);
        let c: Vec<_> = grids.iter().map(|g| g.constraint_fields(None).0).collect();
        for (from, to) in [(1.0, 1.2), (1.2, 1.5), (1.5, 2.0)] {
            let (mut da, mut dh, mut hh) = (0.0f64, 0.0f64, 0.0f64);
            for p in 0..n.pow(3) {
                let x = grids[0].point(p / (n * n), (p / n) % n, p % n);
                let r = x.iter().map(|c| c * c).sum::<f64>().sqrt() / TRUMPET_HORIZON;
                if r > from && r < to {
                    let a = p * st + crate::spacetime::z4c::Z_ALPHA;
                    da = da.max((grids[0].raw()[a] - grids[1].raw()[a]).abs());
                    dh = dh.max((c[0][p] - c[1][p]).abs());
                    hh = hh.max(c[1][p].abs());
                }
            }
            println!("h = {h}, r = {from} to {to} r_h: lapse differs by {da:.2e}, H by {dh:.2e} (H itself {hh:.2e})");
        }
        let m: Vec<_> = grids.iter().map(|g| crate::analysis::horizon::find_horizon(g, [0.0; 3], 1.0, &Default::default()).map(|h| (h.irreducible_mass, h.mean_radius))).collect();
        println!("h = {h}: horizon's mass and radius with orders 3 and 6: {m:?}");
    }
}
