//! How many points the spheres of Ψ₄ need on fields with short waves, and what a run says of them (`run::wave_marks`). The tests
//! with `measure` in their name print what other spheres do on such fields and are run by hand.

use numerical_relativity::analysis::waveforms::{modes, mode_list, RINGS};
use numerical_relativity::analysis::psi4::spin_weighted_ylm;
use numerical_relativity::run::output::RunOutput;
use numerical_relativity::run::runfile::parse;
use numerical_relativity::run::runner::{run_with, RunOptions};
use std::path::{Path, PathBuf};
use numerical_relativity::analysis::horizon::{find_horizon, HorizonSettings};
use numerical_relativity::analysis::psi4::{psi4_mode, sample_psi4};
use numerical_relativity::analysis::sphere::SphereQuadrature;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

type V = [f64; 3];

/// Eight plane waves of wavelength `lambda` in directions of no symmetry: (k, a, b) with a, b two unit vectors across k.
fn plane_waves(lambda: f64) -> Vec<(V, V, V)> {
    let cross = |a: V, b: V| [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
    let unit = |a: V| a.map(|v| v / (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt());
    (0..8)
        .map(|j| {
            let (z, p) = (-0.87 + 0.241 * j as f64, 0.3 + 2.4 * j as f64);
            let s = (1.0f64 - z * z).sqrt();
            let n = [s * p.cos(), s * p.sin(), z];
            let a = unit(cross(n, [0.31, 0.52, 0.79]));
            (n.map(|v| v * std::f64::consts::TAU / lambda), a, cross(n, a))
        })
        .collect()
}

const SYM: [(usize, usize); 6] = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];

/// h_ij and K_ij of the waves, each of amplitude `eps` in Psi4 (h = eps/omega^2); `gauge`: not transverse.
fn waves(ws: &[(V, V, V)], eps: f64, gauge: bool, x: V) -> ([f64; 6], [f64; 6]) {
    let (mut h, mut k) = ([0.0; 6], [0.0; 6]);
    for (j, (q, a, b)) in ws.iter().enumerate() {
        let w2: f64 = q.iter().map(|v| v * v).sum();
        let (s, c) = (q[0] * x[0] + q[1] * x[1] + q[2] * x[2] + j as f64).sin_cos();
        for (o, &(m, n)) in SYM.iter().enumerate() {
            let e = if gauge { (q[m] * a[n] + q[n] * a[m] + q[m] * q[n] / w2.sqrt()) / w2.sqrt() } else { a[m] * a[n] - b[m] * b[n] };
            h[o] += eps / w2 * e * c;
            k[o] -= 0.5 * eps / w2.sqrt() * e * s;
        }
    }
    (h, k)
}

/// The largest error of the modes up to l = 4, over the rms of Ψ₄ on the sphere.
fn worst(got: &[[f64; 2]], want: &[[f64; 2]], rms: f64) -> f64 {
    got.iter().zip(want).map(|(a, b)| (a[0] - b[0]).hypot(a[1] - b[1])).fold(0.0, f64::max) / rms
}

/// Ψ₄ = ₋₂Y_22 and waves of high order with the same strength, exact on the nodes: 12 rings take part of them for l = 2 to 4, 48 none.
#[test]
fn twelve_rings_take_a_short_wave_for_a_low_mode() {
    let read = |rings: usize| {
        let s = SphereQuadrature::new(1.0, rings);
        let p: Vec<[f64; 2]> = s
            .nodes
            .iter()
            .map(|q| {
                let y: Vec<[f64; 2]> = [(2, 2), (22, 0), (24, 2), (23, -22)].iter().map(|&(l, m)| spin_weighted_ylm(-2, l, m, q.theta, q.phi)).collect();
                [y.iter().map(|v| v[0]).sum(), y.iter().map(|v| v[1]).sum()]
            })
            .collect();
        modes(&s, &p, 4)
    };
    let want: Vec<[f64; 2]> = mode_list(4).iter().map(|&lm| [(lm == (2, 2)) as u8 as f64, 0.0]).collect();
    let (few, enough) = (worst(&read(12), &want, 1.0), worst(&read(RINGS), &want, 1.0));
    println!("largest error of a mode: {few:.2e} with 12 rings, {enough:.2e} with {RINGS}");
    assert!(few > 0.05 && enough < 1e-9, "{few:e} {enough:e}");
}

/// The same of gravitational waves of five cells' length in the fields of a grid, through the Weyl tensor and the interpolation.
#[test]
fn twelve_rings_misread_short_waves_in_the_fields() {
    let (n, ws) = (65, plane_waves(5.0));
    let mut z = Z4cGrid::new(n, 1.0, Z4cBoundary::Sommerfeld);
    z.fill_from_adm(|x| {
        let (h, k) = waves(&ws, 1e-6, false, x);
        ([1.0 + h[0], h[1], h[2], 1.0 + h[3], h[4], 1.0 + h[5]], k, 1.0, [0.0; 3])
    });
    let w = z.weyl_fields();
    let read = |rings: usize| {
        let s = SphereQuadrature::new(25.6, rings);
        let p = sample_psi4(&w, z.metric_fields(), n, 1.0, &s);
        (modes(&s, &p, 4), p.iter().zip(&s.nodes).map(|(v, q)| q.weight * (v[0] * v[0] + v[1] * v[1])).sum::<f64>().sqrt())
    };
    let (want, rms) = read(128);
    let (few, enough) = (worst(&read(12).0, &want, rms), worst(&read(RINGS).0, &want, rms));
    println!("largest error of a mode over the rms: {few:.2e} with 12 rings, {enough:.2e} with {RINGS}");
    assert!(few > 0.03 && enough < 1e-3, "{few:e} {enough:e}");
}

fn scratch(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("roemer_wave_spheres_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    d
}

/// A hole at `x`, with the given observers.
fn hole(x: f64, observers: &str) -> String {
    format!("format = 3\n[grid]\nspacing = 0.25\npoints = 33\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nmass = 1.0\nposition = [{x}, 0.047, 0.051]\n[gauge]\ninitial = \"pre-collapsed\"\n[evolution]\nt_end = 0.25\n{observers}")
}

fn run(text: &str, name: &str, dir: &Path, stop: Option<usize>) -> (RunOutput, Vec<String>) {
    let mut lines = Vec::new();
    run_with(&parse(text).unwrap(), name, dir, &[], &RunOptions::default().checkpoint_minutes(1e9).stop_after_steps(stop), |l| lines.push(l.to_string())).unwrap();
    (RunOutput::read(&dir.join(format!("{name}.h5"))).unwrap_or_default(), lines)
}

/// Few rings given: said by `roemer check` and at the run's start, for both observers, and not for a horizon or for 48.
#[test]
fn few_rings_are_warned_of_before_the_run() {
    let text = hole(0.053, "[[observe]]\nkind = \"waves\"\nevery = 0.25\nn_theta = 12\n[[observe]]\nkind = \"psi4\"\nevery = 0.25\nn_theta = 47\n[[observe]]\nkind = \"waves\"\nevery = 0.25\nn_theta = 48\n[[observe]]\nkind = \"adm\"\nevery = 0.25\nn_theta = 12\n");
    let few = |l: &[String]| l.iter().filter(|w| w.contains("rings are few")).cloned().collect::<Vec<_>>();
    let said = few(&parse(&text).unwrap().warnings());
    println!("{said:#?}");
    assert!(said.len() == 2 && said[0].contains("[[observe 1]] waves: n_theta = 12") && said[1].contains("[[observe 2]] psi4: n_theta = 47"));
    let dir = scratch("few");
    assert_eq!(few(&run(&text, "few", &dir, Some(1)).1).len(), 2);
    let _ = std::fs::remove_dir_all(&dir);
}

/// A hole close to the sphere: most of Ψ₄ is in high orders. The log says it once per observer, the output counts the rows, also
/// through a resume; a hole in the middle has no such rows.
#[test]
fn a_run_says_once_that_the_modes_leave_most_of_psi4_out() {
    let dir = scratch("rest");
    let both = "[[observe]]\nkind = \"waves\"\nevery = 0.0625\nradii = [2.4, 2.0]\nn_theta = 48\n[[observe]]\nkind = \"psi4\"\nevery = 0.0625\nradius = 2.0\nn_theta = 12\n";
    let said = |l: &[String]| l.iter().filter(|w| w.contains("Psi4 in orders above")).cloned().collect::<Vec<_>>();
    let (straight, lines) = run(&hole(1.553, both), "straight", &dir, None);
    let (lines, marks) = (said(&lines), |o: &RunOutput| ["waves_short_waves", "psi4_short_waves"].map(|a| o.attr(a).map(str::to_string)));
    println!("{lines:#?}\n{:?}", marks(&straight));
    assert!(lines.len() == 2 && lines[0].contains("observer waves:") && lines[0].contains("radius 2 Psi4") && lines[1].contains("With only 12 rings"), "{lines:#?}");
    assert!(marks(&straight).iter().all(|m| m.as_ref().is_some_and(|m| m.contains("; rows: 5; first at t = 0.0; last at t = 0.25; "))));
    let first = said(&run(&hole(1.553, both), "resumed", &dir, Some(2)).1);
    let (resumed, second) = run(&hole(1.553, both), "resumed", &dir, None);
    assert_eq!((first.len(), said(&second).len()), (2, 0));
    assert_eq!(marks(&resumed), marks(&straight));
    let (middle, lines) = run(&hole(0.053, both), "middle", &dir, None);
    assert!(said(&lines).is_empty() && marks(&middle) == [None, None], "{lines:#?}");
    let _ = std::fs::remove_dir_all(&dir);
}

/// Where no rings are given there are 48, or 2 l_max + 4 if that is more; the output says how many, and a resume keeps them.
#[test]
fn the_default_is_48_rings() {
    let dir = scratch("default");
    let observers = |keys: &str| format!("[[observe]]\nkind = \"waves\"\nevery = 0.0625\n{keys}[[observe]]\nkind = \"psi4\"\nevery = 0.0625\n{keys}");
    let own = run(&hole(0.353, &observers("")), "own", &dir, None).0;
    let given = run(&hole(0.353, &observers("n_theta = 48\n")), "given", &dir, None).0;
    let few = run(&hole(0.353, &observers("n_theta = 12\n")), "few", &dir, None).0;
    for s in ["waves", "psi4"] {
        assert_eq!((own.attr(&format!("{s}_rings")), few.attr(&format!("{s}_rings"))), (Some("48"), Some("12")));
        assert_eq!(own.series(s).unwrap().rows, given.series(s).unwrap().rows);
        assert_ne!(own.series(s).unwrap().rows, few.series(s).unwrap().rows);
    }
    run(&hole(0.353, &observers("")), "resumed", &dir, Some(2));
    let resumed = run(&hole(0.353, &observers("")), "resumed", &dir, None).0;
    for s in ["waves", "psi4"] {
        assert_eq!(own.series(s).unwrap().rows, resumed.series(s).unwrap().rows);
    }
    let _ = std::fs::remove_dir_all(&dir);
    assert_eq!([4, 22, 23, 30].map(numerical_relativity::analysis::waveforms::default_rings), [48, 48, 50, 64]);
}

#[test]
#[ignore = "a measurement"]
fn measure_the_spheres_on_short_waves() {
    for (n, lambda) in [(97usize, 5.0), (97, 8.0), (161, 5.0), (161, 8.0)] {
        let ws = plane_waves(lambda);
        let r = 0.8 * (n as f64 - 1.0) / 2.0;
        for gauge in [false, true] {
            let eps = 1e-6;
            let mut z = Z4cGrid::new(n, 1.0, Z4cBoundary::Sommerfeld);
            z.fill_from_adm(|x| {
                let (h, k) = waves(&ws, eps, gauge, x);
                ([1.0 + h[0], h[1], h[2], 1.0 + h[3], h[4], 1.0 + h[5]], k, 1.0, [0.0; 3])
            });
            let w = z.weyl_fields();
            let read = |nt: usize| {
                let s = SphereQuadrature::new(r, nt);
                let p = sample_psi4(&w, z.metric_fields(), n, 1.0, &s);
                let rms = (p.iter().zip(&s.nodes).map(|(v, q)| q.weight * (v[0] * v[0] + v[1] * v[1])).sum::<f64>()).sqrt();
                let m: Vec<[f64; 2]> = (2..=4).flat_map(|l| (-l..=l).map(move |m| (l, m))).map(|(l, m)| psi4_mode(&s, &p, l, m)).collect();
                (m, rms, z.adm_mass(r, nt), z.adm_angular_momentum_z(r, nt), z.komar_angular_momentum_z(r, nt))
            };
            let want = read(160);
            println!("n {n} lambda {lambda} r {r} gauge {gauge}: sqrt(int |Psi4|^2) {:.3e}, largest mode {:.3e}, adm {:.3e} J {:.3e} komar {:.3e}", want.1, want.0.iter().map(|v| v[0].hypot(v[1])).fold(0.0, f64::max), want.2, want.3, want.4);
            for nt in [12, 16, 24, 32, 48, 64, 96] {
                let g = read(nt);
                let worst = g.0.iter().zip(&want.0).map(|(a, b)| (a[0] - b[0]).hypot(a[1] - b[1])).fold(0.0, f64::max);
                println!("   {nt:3} rings: modes {:.1e} of rms; adm {:+.2e} J {:+.2e} komar {:+.2e}", worst / want.1, g.2 - want.2, g.3 - want.3, g.4 - want.4);
            }
        }
    }
}

#[test]
#[ignore = "a measurement"]
fn measure_the_horizon_on_short_waves() {
    use numerical_relativity::initial_data::punctures::{brill_lindquist, InitialLapse, Puncture};
    // a hole of mass 1 (radius 0.5): 5, 10 and 20 cells to its radius, waves of 5 cells and 1 % in the metric
    for cells in [5.0, 10.0, 20.0] {
        let h = 0.5 / cells;
        let n = (3.4 * cells) as usize * 2 + 1;
        let ws = plane_waves(5.0 * h);
        let bl = brill_lindquist(vec![Puncture { mass: 1.0, position: [0.31 * h, 0.27 * h, 0.23 * h] }], InitialLapse::PreCollapsed);
        for eps in [0.0, 0.01] {
            let mut z = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
            let w2 = (std::f64::consts::TAU / (5.0 * h)).powi(2);
            z.fill_from_adm(|x| {
                let (mut g, mut k, a, b) = bl(x);
                let (dh, dk) = waves(&ws, eps * w2 / 8.0, false, x);
                let psi4 = g[0];
                (0..6).for_each(|c| {
                    g[c] += psi4 * dh[c];
                    k[c] += dk[c];
                });
                (g, k, a, b)
            });
            for (l_max, nt) in [(4, 10), (4, 48), (6, 14), (6, 24), (6, 48), (8, 18), (8, 48)] {
                match find_horizon(&z, [0.31 * h, 0.27 * h, 0.23 * h], 0.5, &HorizonSettings { l_max, n_theta: nt, tol: 1e-7, ..Default::default() }) {
                    Some(f) => println!("cells {cells} eps {eps} l_max {l_max} rings {nt}: M_irr {:.7} expansion {:.1e}", f.irreducible_mass, f.max_expansion),
                    None => println!("cells {cells} eps {eps} l_max {l_max} rings {nt}: none"),
                }
            }
        }
    }
}

/// The neutrinos' spheres take the value of the cell a point lies in.
#[test]
#[ignore = "a measurement"]
fn measure_the_nearest_cell_on_a_sphere() {
    for (r, lambda) in [(20.0f64, 5.0), (38.4, 5.0), (38.4, 8.0), (64.0, 5.0)] {
        let ws = plane_waves(lambda);
        for amp in [0.0, 0.1] {
            // F^i = x^i/r^3 (1 + short waves), at cell centres
            let read = |nt: usize| {
                let s = SphereQuadrature::new(r, nt);
                s.nodes
                    .iter()
                    .map(|q| {
                        let c = q.x.map(|v| v.floor() + 0.5);
                        let rc = (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
                        let f = 1.0 + amp * ws.iter().map(|(k, _, _)| (k[0] * c[0] + k[1] * c[1] + k[2] * c[2]).cos()).sum::<f64>();
                        q.weight * r * r * f * (c[0] * q.x[0] + c[1] * q.x[1] + c[2] * q.x[2]) / (r * rc.powi(3))
                    })
                    .sum::<f64>()
                    / (4.0 * std::f64::consts::PI)
            };
            let want = read(600);
            println!("r {r} lambda {lambda} amp {amp}: {want:.5}; {}", [8, 16, 24, 32, 48, 96].map(|n| format!("{n}: {:+.1e}", read(n) - want)).join("  "));
        }
    }
}

/// What reading five spheres costs, with 12 and with 48 rings, beside the Weyl tensor of the box they lie in.
#[test]
#[ignore = "a measurement"]
fn measure_the_time_of_the_spheres() {
    use std::time::Instant;
    let ws = plane_waves(8.0);
    for n in [65usize, 129] {
        let mut z = Z4cGrid::new(n, 1.0, Z4cBoundary::Sommerfeld);
        z.fill_from_adm(|x| {
            let (h, k) = waves(&ws, 1e-6, false, x);
            ([1.0 + h[0], h[1], h[2], 1.0 + h[3], h[4], 1.0 + h[5]], k, 1.0, [0.0; 3])
        });
        let best = |f: &mut dyn FnMut()| {
            (0..5).map(|_| { let t = Instant::now(); f(); t.elapsed().as_secs_f64() }).fold(f64::MAX, f64::min) * 1e3
        };
        let params = numerical_relativity::spacetime::z4c::Z4cParams::default();
        let weyl = best(&mut || { std::hint::black_box(z.weyl_fields()); });
        let w = z.weyl_fields();
        let mut line = format!("{n}^3: Weyl tensor {weyl:.1} ms");
        for nt in [12, 48] {
            let (mut sample, mut project) = (0.0, 0.0);
            for k in 0..5 {
                let s = SphereQuadrature::new(0.8 * (n / 2) as f64 * (1.0 - 0.1 * k as f64), nt);
                sample += best(&mut || { std::hint::black_box(sample_psi4(&w, z.metric_fields(), n, 1.0, &s)); });
                let p = sample_psi4(&w, z.metric_fields(), n, 1.0, &s);
                project += best(&mut || { std::hint::black_box(modes(&s, &p, 4)); });
            }
            line += &format!("; five spheres of {nt} rings: values {sample:.1} ms, modes to l = 4 {project:.1} ms");
        }
        let step = best(&mut || z.step_rk4(0.25, &params, 0.3));
        println!("{line}; one step of this box alone {step:.0} ms");
    }
}
