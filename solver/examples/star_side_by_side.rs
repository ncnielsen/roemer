//! The TOV star at rest (K = 100, Γ = 2, ρ_c = 1.28e-3) for a comparison with another code, point by point
//! (`verification/side-by-side/star-at-rest/PLAN.md`). As the example `star_drift` of the branch diag/star-drift-0.14,
//! with an even number of points: the star's centre and the mirror planes lie half a cell from the points.
//!
//!     cargo run --release -p numerical-relativity --example star_side_by_side -- OUT key=value ...
//!
//! Keys (defaults): h=0.5 half=24 (outer faces of the cells; the last point lies half a cell inside) t=1000 every=1
//! courant=0.25 bc=1 (NewRad power) | none (plain Sommerfeld) kappa1=0.02 ko=0.1 eta=2 rec=mc|wenoz|ppm|mp5
//! riemann=hlle|hllc atm=1e-10 recovery=atmosphere|keep_density mode=coupled|cowling ck=MINUTES entropy=0|1 (1: after
//! every step the pressure is put back on p = K ρ^Γ) sym=octant (5 mirrored layers) | full (the library's own step)
//! fine=0.5 until=20 coarse=25 (the fields are written at the first step at or after each multiple of `fine` up to `until`, then of `coarse`).
//!
//! Writes OUT.txt (a row per `every`; "c" is the point nearest the centre), OUT.snap and OUT.ck, from which it goes on.
//! face=mean | four_point: the metric at the cells' faces. coldk=0: the K of the thin gas's pressure K ρ^Γ (0: the default).
//! gamma=2 is the Γ of the evolution alone; the star at the start is always made with 2.
//! OUT.snap: f64, little-endian; per time t, then for each point of the octant (x slowest, z fastest; first point at
//! h/2) ρ, p, v^x, v^y, v^z, α, χ, D: 1 + 8 m³ numbers, m = half/h.
//! film=5 (default 0: none) writes OUT.film for pictures, at the steps of that interval: f32, little-endian; t, then for each
//! point of the plane next to z = 0 in the octant (x slowest) ρ, v^x, v^y, v^z, α, χ: 1 + 6 m² numbers.
//! all=1 (default 0) also writes OUT.all at the same steps, for tracing: t, then for each of the same points the
//! whole state, the fields of `Z4cGrid` in their order, then D, S_x, S_y, S_z, τ (times √γ), ρ, v^x, v^y, v^z, p:
//! 1 + (Z4C_FIELDS + 10) m³ numbers. With fine=0 every step up to `until` is written.
use numerical_relativity::hydro::eos::GammaLaw;
use numerical_relativity::hydro::fluid3d::{Atmosphere, FailedRecovery, Fluid3d, FluidZ4c, Tov};
use numerical_relativity::hydro::fluid_options::FluidOptions;
use numerical_relativity::hydro::fluid_scheme::{FaceMetric, Reconstruction, Riemann};
use numerical_relativity::spacetime::z4c::{Shift, Z4cParams, Z4C_FIELDS, Z_ALPHA, Z_AT, Z_BETA, Z_CHI, Z_GAM, Z_GT, Z_KHAT, Z_THETA};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::io::Write;

const K: f64 = 100.0;

/// Ghost layers below the mirror planes (the fluid's metric is flat in a grid's outer two layers, and its stencil is three).
const G: usize = 5;
/// The boundary band of `Z4cGrid`.
const BAND: usize = 3;

enum Bc {
    NewRad(f64),
    Plain,
}

/// The parity of component `f` under the mirror of `axis`.
fn odd(f: usize, axis: usize, vec: &[usize], sym: &[usize]) -> bool {
    const S: [(usize, usize); 6] = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];
    vec.iter().any(|&v| f == v + axis) || sym.iter().any(|&s| (s..s + 6).contains(&f) && (S[f - s].0 == axis) != (S[f - s].1 == axis))
}

/// Fill the layers below the three mirror planes (they lie half a cell below index `G`).
fn mirror(u: &mut [f64], n: usize, st: usize, vec: &[usize], sym: &[usize]) {
    for axis in 0..3 {
        let sg: Vec<f64> = (0..st).map(|f| if odd(f, axis, vec, sym) { -1.0 } else { 1.0 }).collect();
        for i in 0..G {
            for a in 0..n {
                for b in 0..n {
                    let at = |k: usize| match axis {
                        0 => (k * n + a) * n + b,
                        1 => (a * n + k) * n + b,
                        _ => (a * n + b) * n + k,
                    };
                    let (to, from) = (at(i) * st, at(2 * G - 1 - i) * st);
                    for f in 0..st {
                        u[to + f] = sg[f] * u[from + f];
                    }
                }
            }
        }
    }
}

struct Octant {
    bc: Bc,
    n: usize,
    h: f64,
}

impl Octant {
    fn mirror(&self, fz: &mut FluidZ4c) {
        mirror(fz.grid.raw_mut(), self.n, Z4C_FIELDS, &[Z_GAM, Z_BETA], &[Z_GT, Z_AT]);
        mirror(fz.fluid.u.as_flattened_mut(), self.n, 5, &[1], &[]);
    }

    /// The outer band's right-hand side, as `boundary::sommerfeld_rhs_newrad` and `sommerfeld_rhs` on the full grid.
    fn boundary(&self, z: &[f64], rhs: &mut [f64]) {
        let (n, h, st) = (self.n, self.h, Z4C_FIELDS);
        let x = |i: usize| (i as f64 - G as f64 + 0.5) * h;
        let id = |i: usize, j: usize, k: usize| ((i * n + j) * n + k) * st;
        let c = 1.0 / (12.0 * h);
        let d1 = |u: &dyn Fn(usize) -> f64, i: usize| {
            if i == n - 1 {
                -c * (-25.0 * u(n - 1) + 48.0 * u(n - 2) - 36.0 * u(n - 3) + 16.0 * u(n - 4) - 3.0 * u(n - 5))
            } else if i == n - 2 {
                -c * (-3.0 * u(n - 1) - 10.0 * u(n - 2) + 18.0 * u(n - 3) - 6.0 * u(n - 4) + u(n - 5))
            } else {
                c * (-u(i + 2) + 8.0 * u(i + 1) - 8.0 * u(i - 1) + u(i - 2))
            }
        };
        let somm = |i: usize, j: usize, k: usize, f: usize| {
            let flat = if [Z_CHI, Z_ALPHA, Z_GT, Z_GT + 3, Z_GT + 5].contains(&f) { 1.0 } else { 0.0 };
            let v = if f == Z_ALPHA { std::f64::consts::SQRT_2 } else { 1.0 };
            let w = |p: usize| z[p + f] - flat;
            let (a, b, g) = (x(i), x(j), x(k));
            let r = (a * a + b * b + g * g).sqrt();
            let (dx, dy, dz) = (d1(&|q| w(id(q, j, k)), i), d1(&|q| w(id(i, q, k)), j), d1(&|q| w(id(i, j, q)), k));
            (-v * ((a * dx + b * dy + g * dz) / r + w(id(i, j, k)) / r), r)
        };
        let hi = n - BAND;
        for i in G..n {
            for j in G..n {
                for k in G..n {
                    if i < hi && j < hi && k < hi {
                        continue;
                    }
                    for f in 0..st {
                        let (s, r) = somm(i, j, k, f);
                        let mut v = s;
                        if let Bc::NewRad(p) = self.bc {
                            let (a, b, g) = (i.min(hi - 1), j.min(hi - 1), k.min(hi - 1));
                            let (si, ri) = somm(a, b, g, f);
                            v += (rhs[id(a, b, g) + f] - si) * (ri / r).powf(p);
                        }
                        rhs[id(i, j, k) + f] = v;
                    }
                }
            }
        }
    }

    /// One step (the TVD RK3 of `FluidZ4c::step`, `Fluid3d::step`), the mirror planes filled after every stage.
    fn step(&self, fz: &mut FluidZ4c, mode: &str, dt: f64) -> Result<(), String> {
        let (z0, u0) = (fz.grid.raw().to_vec(), fz.fluid.u.clone());
        for (a, b, c) in [(1.0, 0.0, 1.0), (0.75, 0.25, 0.25), (1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0)] {
            if mode != "cowling" {
                fz.fluid.refresh_metric(&fz.grid);
            }
            let kf = if mode == "matter" {
                None
            } else {
                let u = fz.fluid.u.clone();
                Some(fz.fluid.rhs(&u)?)
            };
            if mode != "cowling" {
                if mode == "coupled" {
                    fz.grid.set_source(Some(std::sync::Arc::new(fz.fluid.stress_energy())));
                }
                let mut k = fz.grid.rhs(&fz.params, fz.eps_ko);
                self.boundary(fz.grid.raw(), &mut k);
                for ((z, z0), k) in fz.grid.raw_mut().iter_mut().zip(&z0).zip(&k) {
                    *z = a * z0 + b * *z + c * dt * k;
                }
            }
            if let Some(k) = kf {
                for ((u, u0), k) in fz.fluid.u.iter_mut().zip(&u0).zip(&k) {
                    for v in 0..5 {
                        u[v] = a * u0[v] + b * u[v] + c * dt * k[v];
                    }
                }
            }
            self.mirror(fz);
        }
        if mode == "matter" {
            return Ok(());
        }
        if mode == "coupled" {
            fz.fluid.refresh_metric(&fz.grid);
        }
        fz.fluid.update_primitives()
    }
}

/// Put the fluid back on p = K ρ^Γ (Γ = 2): D and S_i kept, τ recomputed.
fn isentropic(fz: &mut FluidZ4c) {
    let n = fz.grid.n();
    let atm = 1e2 * fz.fluid.rho_atm;
    for p in 0..n * n * n {
        let q = fz.fluid.q[p];
        if q[0] <= atm {
            continue;
        }
        let u = fz.fluid.u[p];
        let b = &fz.grid.raw()[p * Z4C_FIELDS..(p + 1) * Z4C_FIELDS];
        let chi = b[Z_CHI];
        let sg = chi.powf(-1.5);
        let gt: [f64; 6] = std::array::from_fn(|c| b[Z_GT + c]);
        let gi = numerical_relativity::spacetime::z4c::inverse(&gt);
        let s = [u[1] / sg, u[2] / sg, u[3] / sg];
        let s2 = chi * (gi[0] * s[0] * s[0] + gi[3] * s[1] * s[1] + gi[5] * s[2] * s[2] + 2.0 * (gi[1] * s[0] * s[1] + gi[2] * s[0] * s[2] + gi[4] * s[1] * s[2]));
        let d = u[0] / sg;
        // W from D and S: W² = 1 + S²/(D h(D/W))², by fixed point (speeds are small)
        let mut w = 1.0f64;
        for _ in 0..30 {
            let h = 1.0 + 2.0 * K * d / w;
            w = (1.0 + s2 / (d * h).powi(2)).sqrt();
        }
        let rho = d / w;
        let (pr, h) = (K * rho * rho, 1.0 + 2.0 * K * rho);
        let e = d * h * w;
        fz.fluid.u[p][4] = sg * (e - pr) - u[0];
        let up = [gi[0] * s[0] + gi[1] * s[1] + gi[2] * s[2], gi[1] * s[0] + gi[3] * s[1] + gi[4] * s[2], gi[2] * s[0] + gi[4] * s[1] + gi[5] * s[2]];
        fz.fluid.q[p] = [rho, chi * up[0] / e, chi * up[1] / e, chi * up[2] / e, pr];
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let out = args.first().expect("OUT").clone();
    let known = ["h", "half", "t", "every", "fine", "until", "coarse", "courant", "bc", "kappa1", "ko", "eta", "rec", "riemann", "atm", "mode", "entropy", "ck", "sym", "recovery", "all", "gamma", "face", "coldk", "film"];
    for a in &args[1..] {
        assert!(a.split_once('=').is_some_and(|(k, _)| known.contains(&k)), "unknown argument {a}");
    }
    let get = |k: &str, d: &str| args[1..].iter().rev().find_map(|a| a.strip_prefix(&format!("{k}=")).map(String::from)).unwrap_or(d.to_string());
    let num = |k: &str, d: &str| get(k, d).parse::<f64>().unwrap_or_else(|_| panic!("{k}: a number"));
    let (h, half, t_end) = (num("h", "0.5"), num("half", "24"), num("t", "1000"));
    let octant = get("sym", "octant") == "octant";
    let nh = (half / h).round() as usize;
    let (n, c) = if octant { (nh + G, G) } else { (2 * nh, nh) };
    let shift = (c as f64 - 0.5 - (n - 1) as f64 / 2.0) * h; // the star's centre in the library's (grid-centred) coordinates
    let place = |x: [f64; 3]| x.map(|x| x - shift);
    let dt = num("courant", "0.25") * h;
    let tov = Tov::solve(K, 2.0, 1.28e-3);
    let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
    let bc = get("bc", "1");
    match bc.as_str() {
        _ if octant => g.set_prescribed_boundary(true),
        "none" => {}
        p => g.set_radpower(Some(p.parse().expect("bc"))),
    }
    g.fill_from_adm(|x| tov.at(place(x)).0);
    let rec = match get("rec", "mc").as_str() {
        "mc" => Reconstruction::Mc,
        "wenoz" => Reconstruction::WenoZ,
        "ppm" => Reconstruction::Ppm,
        "mp5" => Reconstruction::Mp5,
        r => panic!("rec {r}"),
    };
    let rie = match get("riemann", "hlle").as_str() {
        "hlle" => Riemann::Hlle,
        "hllc" => Riemann::Hllc,
        r => panic!("riemann {r}"),
    };
    let opts = FluidOptions::new(GammaLaw { gamma: num("gamma", "2") }, num("atm", "1e-10")).with_atmosphere(Atmosphere { cold_k: (num("coldk", "0") > 0.0).then(|| num("coldk", "0")), ..Atmosphere::default() }).with_face_metric(FaceMetric::parse(&get("face", "mean")).expect("face")).with_reconstruction(rec).with_riemann(rie).with_failed_recovery(match get("recovery", "atmosphere").as_str() {
        "atmosphere" => FailedRecovery::Atmosphere,
        "keep_density" => FailedRecovery::KeepDensity,
        r => panic!("recovery {r}"),
    });
    let fluid = Fluid3d::new(&g, opts, |x| tov.at(place(x)).1);
    let mut p = Z4cParams::default().with_damping(num("kappa1", "0.02"), 0.0);
    p = p.with_shift(Shift::gamma_driver(num("eta", "2")));
    let mut fz = FluidZ4c { grid: g, fluid, params: p, eps_ko: num("ko", "0.1") };
    let (mode, entropy, ck_min) = (get("mode", "coupled"), get("entropy", "0") == "1", num("ck", "10"));
    let steps = (t_end / dt).round() as usize;
    let every = ((num("every", "1") / dt).round() as usize).max(1);
    let (fine, until, coarse) = (num("fine", "0.5"), num("until", "20"), num("coarse", "25"));
    // the first step at or after each multiple of `every`, the other code's rule: the same steps in both
    let passed = |s: usize, every: f64| if every > 0.0 { (s as f64 * dt / every + 1e-9).floor() } else { s as f64 };
    let due = |s: usize, every: f64| s == 0 || passed(s, every) > passed(s - 1, every);
    let oct = octant.then(|| {
        mirror(fz.grid.raw_mut(), n, Z4C_FIELDS, &[Z_GAM, Z_BETA], &[Z_GT, Z_AT]);
        let bc = match bc.as_str() {
            "none" => Bc::Plain,
            p => Bc::NewRad(p.parse().expect("bc")),
        };
        Octant { bc, n, h }
    });
    let (ftxt, fprof, fck) = (format!("{out}.txt"), format!("{out}.snap"), format!("{out}.ck"));
    let (fall, all) = (format!("{out}.all"), get("all", "0") == "1");
    let (ffilm, film) = (format!("{out}.film"), num("film", "0"));
    let mut first = 0;
    if let Ok(b) = std::fs::read(&fck) {
        let v: Vec<f64> = b.chunks(8).map(|x| f64::from_le_bytes(x.try_into().unwrap())).collect();
        let (nz, nf) = (fz.grid.raw().len(), n * n * n);
        assert_eq!(v.len(), 1 + nz + 10 * nf, "{fck}: another grid");
        first = v[0] as usize;
        fz.grid.raw_mut().copy_from_slice(&v[1..1 + nz]);
        for i in 0..nf {
            for k in 0..5 {
                fz.fluid.u[i][k] = v[1 + nz + 5 * i + k];
                fz.fluid.q[i][k] = v[1 + nz + 5 * nf + 5 * i + k];
            }
        }
        fz.fluid.refresh_metric(&fz.grid);
        println!("resumed at step {first}");
    } else {
        std::fs::write(&ftxt, format!("# {} n={n}\n# t rho_c alpha_c K_c chi_c Theta_c p/(K rho^2)_c rest_mass <p/(K rho^2)>_D E_kin Theta_max H_rms(r<7) H_rms(9..18) M_rms(r<18) v_rms(r<6.5)\n", args.join(" "))).unwrap();
        std::fs::write(&fprof, []).unwrap();
        if all {
            std::fs::write(&fall, []).unwrap();
        }
        if film > 0.0 {
            std::fs::write(&ffilm, []).unwrap();
        }
    }
    let mut txt = std::fs::OpenOptions::new().append(true).open(&ftxt).unwrap();
    let mut pf = std::fs::OpenOptions::new().append(true).open(&fprof).unwrap();
    let mut af = all.then(|| std::fs::OpenOptions::new().append(true).create(true).open(&fall).unwrap());
    let mut ff = (film > 0.0).then(|| std::fs::OpenOptions::new().append(true).create(true).open(&ffilm).unwrap());
    if mode == "matter" {
        fz.grid.set_source(Some(std::sync::Arc::new(fz.fluid.stress_energy())));
    }
    let (start, mut last) = (std::time::Instant::now(), std::time::Instant::now());
    for s in first..=steps {
        let t = s as f64 * dt;
        if s % every == 0 && (s > first || s == 0) {
            let (q, u) = (&fz.fluid.q, &fz.fluid.u);
            let i = (c * n + c) * n + c;
            let ge = |f: usize| fz.grid.get(c, c, c, f);
            let (mut md, mut sd, mut ek) = (0.0, 0.0, 0.0);
            let mut m0 = 0.0;
            // the length of v^i in the coordinates, root mean square over the points with r < 6.5, as in balance/short_runs.py
            let (mut v2, mut nv) = (0.0, 0.0);
            // an octant without its mirrored layers, times 8
            let wt = |i: usize| if !octant || i >= G { 1.0 } else { 0.0 };
            for (p, (q, u)) in q.iter().zip(u).enumerate() {
                let w = wt(p / (n * n)) * wt(p / n % n) * wt(p % n) * if octant { 8.0 } else { 1.0 };
                m0 += w * u[0];
                let from_centre = |i: usize| ((i as f64 - c as f64 + 0.5) * h).powi(2);
                if w > 0.0 && from_centre(p / (n * n)) + from_centre(p / n % n) + from_centre(p % n) < 6.5 * 6.5 {
                    v2 += w * (q[1] * q[1] + q[2] * q[2] + q[3] * q[3]);
                    nv += w;
                }
                if q[0] > 1e-6 {
                    md += w * u[0];
                    sd += w * u[0] * q[4] / (K * q[0] * q[0]);
                    ek += 0.5 * w * (u[1] * q[1] + u[2] * q[2] + u[3] * q[3]);
                }
            }
            let th = fz.grid.raw().chunks(Z4C_FIELDS).fold(0.0f64, |m, z| m.max(z[Z_THETA].abs()));
            let src = |ix: usize, iy: usize, iz: usize, sg: f64| {
                let w = u[(ix * n + iy) * n + iz];
                ((w[4] + w[0]) / sg, [w[1] / sg, w[2] / sg, w[3] / sg])
            };
            let cs = |a: f64, b: f64| fz.grid.constraints_in_shell_with([shift; 3], a, b, Some(&src));
            let (o, far) = (half - 4.0 * h, 0.75 * half);
            let (a, b, all) = (cs(0.0, 7.0), cs(9.0, far.min(o)), cs(0.0, far.min(o)));
            writeln!(
                txt,
                "{t:.4} {:.10e} {:.10e} {:.4e} {:.10e} {:.4e} {:.10e} {:.10e} {:.10e} {:.4e} {th:.4e} {:.4e} {:.4e} {:.4e} {:.10e}",
                q[i][0], ge(Z_ALPHA), ge(Z_KHAT) + 2.0 * ge(Z_THETA), ge(Z_CHI), ge(Z_THETA), q[i][4] / (K * q[i][0] * q[i][0]), m0 * h * h * h, sd / md, ek * h * h * h,
                a.hamiltonian_rms, b.hamiltonian_rms, all.momentum_rms, (v2 / nv).sqrt()
            )
            .unwrap();
        }
        if (due(s, coarse) || (s as f64 * dt <= until && due(s, fine))) && (s > first || s == 0) {
            let mut v = vec![t];
            for (ix, iy, iz) in (c..n).flat_map(|i| (c..n).flat_map(move |j| (c..n).map(move |k| (i, j, k)))) {
                let i = (ix * n + iy) * n + iz;
                let (q, z) = (&fz.fluid.q[i], &fz.grid.raw()[i * Z4C_FIELDS..(i + 1) * Z4C_FIELDS]);
                v.extend([q[0], q[4], q[1], q[2], q[3], z[Z_ALPHA], z[Z_CHI], fz.fluid.u[i][0]]);
            }
            pf.write_all(&v.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>()).unwrap();
            if let Some(af) = &mut af {
                let mut v = vec![t];
                for (ix, iy, iz) in (c..n).flat_map(|i| (c..n).flat_map(move |j| (c..n).map(move |k| (i, j, k)))) {
                    let i = (ix * n + iy) * n + iz;
                    v.extend_from_slice(&fz.grid.raw()[i * Z4C_FIELDS..(i + 1) * Z4C_FIELDS]);
                    v.extend(fz.fluid.u[i]);
                    v.extend(fz.fluid.q[i]);
                }
                af.write_all(&v.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>()).unwrap();
            }
        }
        if let Some(ff) = ff.as_mut().filter(|_| due(s, film) && (s > first || s == 0)) {
            let mut v = vec![t as f32];
            for (ix, iy) in (c..n).flat_map(|i| (c..n).map(move |j| (i, j))) {
                let i = (ix * n + iy) * n + c;
                let (q, z) = (&fz.fluid.q[i], &fz.grid.raw()[i * Z4C_FIELDS..(i + 1) * Z4C_FIELDS]);
                v.extend([q[0], q[1], q[2], q[3], z[Z_ALPHA], z[Z_CHI]].map(|x| x as f32));
            }
            ff.write_all(&v.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>()).unwrap();
        }
        if s > first && (last.elapsed().as_secs_f64() > 60.0 * ck_min || s == steps) {
            let mut v = vec![s as f64];
            v.extend_from_slice(fz.grid.raw());
            v.extend(fz.fluid.u.iter().flatten());
            v.extend(fz.fluid.q.iter().flatten());
            std::fs::write(format!("{fck}.new"), v.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>()).unwrap();
            std::fs::rename(format!("{fck}.new"), &fck).unwrap();
            last = std::time::Instant::now();
            println!("t = {t}, {:.3} s per step", start.elapsed().as_secs_f64() / (s - first) as f64);
        }
        if s < steps {
            match mode.as_str() {
                m if oct.is_some() => oct.as_ref().unwrap().step(&mut fz, m, dt).unwrap_or_else(|e| panic!("t = {t}: {e}")),
                "coupled" => fz.step(dt).unwrap_or_else(|e| panic!("t = {t}: {e}")),
                "cowling" => fz.fluid.step(dt).unwrap_or_else(|e| panic!("t = {t}: {e}")),
                m => panic!("mode {m} (matter: sym=octant only)"),
            }
            if entropy {
                isentropic(&mut fz);
                if let Some(o) = &oct {
                    o.mirror(&mut fz);
                }
            }
        }
    }
}
