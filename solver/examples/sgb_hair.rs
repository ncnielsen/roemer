//! Scalar hair growing on a Kerr black hole in scalar–Gauss–Bonnet gravity: East & Ripley 2021 (arXiv:2011.03547), Fig. 2.
//! Kerr–Schild data of mass 1 with φ = ∂_tφ = 0 (which solve the constraints, their Sec. III D), H_a fixed in time,
//! (Ã, Â) = (0.2, 0.4), κ = −1; nested boxes, an excised sphere, a radiative outer boundary.
//!
//!     sgb_hair OUT SPIN LAMBDA H_FINEST POINTS LEVELS T_END EXCISION_RADIUS
//!
//! Writes OUT.csv (t, ⟨φ⟩ on the horizon, M_irr, J, M, mean coordinate radius) and OUT.ckpt, from which it resumes.
use numerical_relativity::spacetime::gh::{data::KerrSchild, tree::GhTree, Excision, GhBoundary};
use numerical_relativity::analysis::horizon::{find_horizon, horizon_spin, HorizonSettings};
use numerical_relativity::spacetime::sgb::{equations::MghParams, grid, horizon::average_scalar};
use std::io::{Read, Write};

fn save(path: &str, tree: &GhTree) -> std::io::Result<()> {
    let tmp = format!("{path}.tmp");
    let mut f = std::io::BufWriter::new(std::fs::File::create(&tmp)?);
    let mut put = |v: &[f64]| -> std::io::Result<()> {
        f.write_all(&(v.len() as u64).to_le_bytes())?;
        v.iter().try_for_each(|x| f.write_all(&x.to_le_bytes()))
    };
    put(&[tree.t])?;
    for n in tree.levels.iter().flatten() {
        put(n.grid.raw())?;
        put(n.older().unwrap_or(&[]))?;
    }
    f.flush()?;
    std::fs::rename(tmp, path)
}

fn load(path: &str, tree: &mut GhTree) -> Option<()> {
    let mut f = std::io::BufReader::new(std::fs::File::open(path).ok()?);
    let mut get = || -> Option<Vec<f64>> {
        let mut b = [0u8; 8];
        f.read_exact(&mut b).ok()?;
        let mut v = vec![0u8; 8 * u64::from_le_bytes(b) as usize];
        f.read_exact(&mut v).ok()?;
        Some(v.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect())
    };
    tree.t = get()?[0];
    for n in tree.levels.iter_mut().flatten() {
        let v = get()?;
        assert_eq!(v.len(), n.grid.raw().len(), "a checkpoint of other boxes");
        n.grid.raw_mut().copy_from_slice(&v);
        let o = get()?;
        n.set_older((!o.is_empty()).then_some(o));
    }
    Some(())
}

/// Advances the tree by (dt, steps) and leaves the result in it.
pub type Stepper = Box<dyn FnMut(&mut GhTree, f64, usize) -> Result<(), String>>;

#[allow(dead_code)] // the GPU driver includes this file and has its own main
fn main() {
    run(|_, kernel| {
        let k = *kernel;
        Ok(Box::new(move |tree: &mut GhTree, dt, steps| {
            (0..steps).for_each(|_| tree.step_kernel_with(dt, &k, eps_ko(), &|_, _| {}));
            Ok(())
        }))
    });
}

/// The dissipation (SGB_KO, 0.1 unless given).
pub fn eps_ko() -> f64 {
    std::env::var("SGB_KO").map_or(0.1, |v| v.parse().expect("a number"))
}

/// The run, with the stepping (dissipation [`eps_ko`]) left to the caller: `make` gets the tree it starts from.
pub fn run(make: impl Fn(&GhTree, &grid::SgbKernel) -> Result<Stepper, String>) {
    let a: Vec<String> = std::env::args().collect();
    assert!(a.len() == 9, "usage: sgb_hair OUT SPIN LAMBDA H_FINEST POINTS LEVELS T_END EXCISION_RADIUS");
    let f = |i: usize| a[i].parse::<f64>().expect("a number");
    let (out, spin, lambda, hf, n, levels, t_end, rex) = (&a[1], f(2), f(3), f(4), f(5) as usize, f(6) as usize, f(7), f(8));
    let mut params = MghParams { kappa: -1.0, ..Default::default() };
    if let Ok(v) = std::env::var("SGB_MGH") {
        let v: Vec<f64> = v.split(',').map(|x| x.parse().expect("A_TILDE,A_HAT,KAPPA")).collect();
        (params.a_tilde, params.a_hat, params.kappa) = (v[0], v[1], v[2]);
    }
    let kernel = grid::SgbKernel { lambda, params, velocity: [0.0; 3] };
    let ks = KerrSchild { spin, ..KerrSchild::schwarzschild(1.0) };
    let h0 = hf * (1u64 << (levels - 1)) as f64;
    let mut tree = GhTree::nested_with(n, h0, levels, [0.0; 3], GhBoundary::Radiative, &grid::flat()).unwrap();
    // SGB_OFF=inner,outer: the coupling falls to zero between these Kerr–Schild radii (inside the horizon, 1 + √(1 − a²))
    let off = std::env::var("SGB_OFF").ok().map(|v| {
        let (i, o) = v.split_once(',').expect("inner,outer");
        (i.parse::<f64>().expect("a radius"), o.parse::<f64>().expect("a radius"))
    });
    println!("the coupling is switched off between {off:?}");
    tree.fill_with(|x, row| {
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        // inside the excision nothing evolved reads the data; keep away from the ring
        let y = if r > 0.75 { x } else if r > 0.0 { x.map(|v| v * 0.75 / r) } else { [0.75, 0.0, 0.0] };
        row.copy_from_slice(&grid::fields(&ks, 0.0, y, [0.0; 2], params.a_tilde));
        if let Some((inner, outer)) = off {
            // the Kerr–Schild radius, constant on the horizon: (x² + y²)/(R² + a²) + z²/R² = 1
            let q = 0.5 * (r * r - spin * spin);
            let big_r = (q + (q * q + (spin * x[2]).powi(2)).sqrt()).sqrt();
            row[grid::W] = grid::switch_off(big_r, inner, outer);
        }
    });
    // SGB_SHIFT=0 leaves the shift term out
    tree.set_shift_term(std::env::var("SGB_SHIFT").map_or(true, |v| v != "0"));
    // simple excision with a copy reach of 3, or (SGB_ONE_SIDED=1) one-sided differences at the surface
    if std::env::var("SGB_ONE_SIDED").is_ok_and(|v| v == "1") {
        tree.set_copy_rhs(false).unwrap();
    } else {
        tree.set_copy_reach(3).unwrap();
    }
    tree.set_excision(Some(Excision { centre: [0.0; 3], radius: rex })).unwrap();
    let g = &tree.levels[levels - 1][0].grid;
    let reach = g.copy_list().iter().map(|c| {
        let x = g.point(c.point / (n * n), (c.point / n) % n, c.point % n);
        (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt()
    });
    println!("points with copied time derivatives reach r = {:.3} (they must stay well inside the horizon)", reach.fold(0.0, f64::max));
    let (csv, ckpt) = (format!("{out}.csv"), format!("{out}.ckpt"));
    let resumed = load(&ckpt, &mut tree).is_some();
    let t0 = tree.t;
    if resumed {
        // drop the rows after the checkpoint
        let text = std::fs::read_to_string(&csv).unwrap_or_default();
        let keep: Vec<&str> = text.lines().filter(|l| l.split(',').next().and_then(|t| t.parse::<f64>().ok()).is_none_or(|t| t <= t0 + 1e-9)).collect();
        std::fs::write(&csv, keep.join("\n") + "\n").unwrap();
        println!("resumed at t = {t0}");
    } else {
        std::fs::write(&csv, "t,phi_ah,m_irr,j,m,radius\n").unwrap();
    }
    let dt = 0.25 * h0;
    let steps = (t_end / dt).round() as usize;
    let done = (t0 / dt).round() as usize;
    let clock = std::time::Instant::now();
    let observe = |tree: &GhTree| {
        let g = &tree.levels[levels - 1][0].grid;
        let z = grid::gh_view(g).unwrap().to_z4c();
        let row = match find_horizon(&z, [0.0; 3], 2.6f64.min(0.85 * 0.5 * (n - 1) as f64 * hf), &HorizonSettings::default()) {
            Some(h) => {
                let j = if spin == 0.0 { 0.0 } else { horizon_spin(&z, &h, 24).map_or(f64::NAN, |s| s.angular_momentum[2]) };
                let mi = h.irreducible_mass;
                let m = (mi * mi + j * j / (4.0 * mi * mi)).sqrt();
                let (phi, area) = average_scalar(g, &h, 24).unwrap_or((f64::NAN, f64::NAN));
                assert!(area.is_nan() || (area / h.area - 1.0).abs() < 0.02, "the horizon's area: {area} against {}", h.area);
                [tree.t, phi, mi, j, m, h.mean_radius]
            }
            None => [tree.t, f64::NAN, f64::NAN, f64::NAN, f64::NAN, f64::NAN],
        };
        let line = row.map(|v| format!("{v:.8}")).join(",");
        writeln!(std::fs::OpenOptions::new().append(true).open(&csv).unwrap(), "{line}").unwrap();
        println!("{line}  ({:.0} s)", clock.elapsed().as_secs_f64());
    };
    if !resumed {
        observe(&tree);
    }
    let mut step = make(&tree, &kernel).expect("the stepper");
    let mut s = done;
    while s < steps {
        // to the next measurement (every second step)
        let m = (2 - s % 2).min(steps - s);
        step(&mut tree, dt, m).expect("a step");
        s += m;
        tree.t = s as f64 * dt;
        if !tree.finite() {
            println!("FAILED: not finite at t = {}", tree.t);
            std::process::exit(2);
        }
        observe(&tree);
        if s % 10 == 0 || s == steps {
            save(&ckpt, &tree).expect("the checkpoint");
        }
    }
}
