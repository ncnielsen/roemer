//! Where does the rest mass of a star on one level go? (`verification/soft-checks/lost_mass/PLAN.md`): the TOV star of
//! `tov_oscillation` in one octant (the tool of the star's drift, `verification/soft-checks/star_drift`), with the rest mass
//! counted in every step in two parts: its change during the fluxes, and at the end-of-step reset, by the reset's path; both also
//! in shells of the coordinate radius.
//!
//!     cargo run --release -p numerical-relativity --features internals --example lost_mass -- OUT key=value ...
//!
//! Keys (defaults: the run file `star_box24_h0375.toml` at h = 0.5): h=0.5 half=24 t=1000 every=1 profile=25 courant=0.25
//! bc=1 (NewRad power; `none`: plain Sommerfeld; `fixed`: the band held at the exact star) kappa1=0.02 ko=0.1 eta=2
//! lapse=1+log|harmonic|frozen shift=driver|frozen form=z4c|ccz4|bssn rec=mc|wenoz|ppm|mp5 riemann=hlle|hllc
//! atm=1e-10 recovery=keep_density|atmosphere (as run files) mode=coupled|cowling|matter (`matter`: the fluid's primitives held, the spacetime evolves)
//! bc=exact: the Sommerfeld condition for the difference from the exact star. sym=octant (default) | full: one octant with
//! mirror planes (5 ghost layers; the same operations as the library's full grid, equal to round-off) or the library's step.
//! entropy=0|1 (1: after every step the pressure is put back on p = K ρ^Γ, D and S_i kept) ck=MINUTES.
//!
//! thr=100: the atmosphere's threshold (D at or below thr × atm is reset).
//!
//! Writes OUT.txt and OUT.bud (rows per `every`; the budget and the shells, cumulative) and OUT.prof (the fields along the x axis, f64: t, then 27 values per point),
//! and OUT.ck, from which it goes on if it exists.
use numerical_relativity::hydro::eos::GammaLaw;
use numerical_relativity::hydro::fluid3d::{Atmosphere, FailedRecovery, Fluid3d, FluidZ4c, Tov};
use numerical_relativity::hydro::fluid_options::FluidOptions;
use numerical_relativity::hydro::fluid_scheme::{Reconstruction, Riemann};
use numerical_relativity::spacetime::z4c::{Formulation, Lapse, Shift, Z4cParams, Z4C_FIELDS, Z_ALPHA, Z_AT, Z_BETA, Z_CHI, Z_GAM, Z_GT, Z_KHAT, Z_THETA};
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
    Fixed,
    Exact(Vec<f64>),
}

/// The parity of component `f` under the mirror of `axis`.
fn odd(f: usize, axis: usize, vec: &[usize], sym: &[usize]) -> bool {
    const S: [(usize, usize); 6] = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];
    vec.iter().any(|&v| f == v + axis) || sym.iter().any(|&s| (s..s + 6).contains(&f) && (S[f - s].0 == axis) != (S[f - s].1 == axis))
}

/// Fill the layers below the three mirror planes (index `G` is on the plane).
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
                    let (to, from) = (at(i) * st, at(2 * G - i) * st);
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
        let x = |i: usize| (i as f64 - G as f64) * h;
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
            let w = |p: usize| match &self.bc {
                Bc::Exact(z0) => z[p + f] - z0[p + f],
                _ => z[p + f] - flat,
            };
            let (a, b, g) = (x(i), x(j), x(k));
            let r = (a * a + b * b + g * g).sqrt();
            let (dx, dy, dz) = (d1(&|q| w(id(q, j, k)), i), d1(&|q| w(id(i, q, k)), j), d1(&|q| w(id(i, j, q)), k));
            (-v * ((a * dx + b * dy + g * dz) / r + w(id(i, j, k)) / r), r)
        };
        if matches!(self.bc, Bc::Fixed) {
            return;
        }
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
    fn step(&self, fz: &mut FluidZ4c, mode: &str, dt: f64, b: &mut Budget) -> Result<(), String> {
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
        b.before_reset(fz);
        fz.fluid.update_primitives()?;
        b.after_reset(fz);
        Ok(())
    }
}

/// The outer radii of the map's shells (the star's surface is at 8.13; the last shell has no end).
const SHELLS: [f64; 10] = [4.0, 6.0, 7.0, 7.5, 8.0, 8.5, 9.0, 10.0, 12.0, f64::INFINITY];

/// The rest mass per shell, and its changes since the start: during the fluxes, and at the reset by path (D at or below the
/// threshold; τ ≤ 0; any other), with the cells reset (weighted as their mass) and the largest D a path took.
struct Budget {
    shell: Vec<u8>,
    weight: Vec<f64>,
    d: Vec<[f64; 2]>,
    path: Vec<u8>,
    mass: [f64; 10],
    flux: [f64; 10],
    reset: [[f64; 10]; 3],
    cells: [f64; 3],
    largest: [f64; 3],
}

impl Budget {
    fn new(fz: &FluidZ4c, h: f64) -> Self {
        let n = fz.grid.n();
        let at = |p: usize| [p / (n * n), p / n % n, p % n];
        // a point's share of its cell, times 8 octants, times h³
        let weight: Vec<f64> = (0..n * n * n).map(|p| at(p).iter().map(|&i| if i > G { 1.0 } else if i == G { 0.5 } else { 0.0 }).product::<f64>() * 8.0 * h * h * h).collect();
        let shell = (0..n * n * n)
            .map(|p| {
                let r = at(p).iter().map(|&i| ((i as f64 - G as f64) * h).powi(2)).sum::<f64>().sqrt();
                SHELLS.iter().position(|&s| r < s).unwrap() as u8
            })
            .collect();
        let mut b = Self { shell, weight, d: vec![[0.0; 2]; n * n * n], path: vec![0; n * n * n], mass: [0.0; 10], flux: [0.0; 10], reset: [[0.0; 10]; 3], cells: [0.0; 3], largest: [0.0; 3] };
        b.mass = b.shells(fz);
        b
    }
    fn shells(&self, fz: &FluidZ4c) -> [f64; 10] {
        let mut m = [0.0; 10];
        for (p, u) in fz.fluid.u.iter().enumerate() {
            m[self.shell[p] as usize] += self.weight[p] * u[0];
        }
        m
    }
    fn before_reset(&mut self, fz: &FluidZ4c) {
        let m = self.shells(fz);
        for s in 0..10 {
            self.flux[s] += m[s] - self.mass[s];
        }
        let cut = fz.fluid.atm.threshold * fz.fluid.rho_atm;
        for (p, u) in fz.fluid.u.iter().enumerate() {
            let sg = fz.grid.raw()[p * Z4C_FIELDS + Z_CHI].powf(-1.5);
            self.d[p] = [u[0], u[0] / sg];
            self.path[p] = if u[0] / sg <= cut { 0 } else if u[4] <= 0.0 { 1 } else { 2 };
        }
    }
    fn after_reset(&mut self, fz: &FluidZ4c) {
        for (p, u) in fz.fluid.u.iter().enumerate() {
            if u[0] != self.d[p][0] && self.weight[p] > 0.0 {
                let k = self.path[p] as usize;
                self.reset[k][self.shell[p] as usize] += self.weight[p] * (u[0] - self.d[p][0]);
                self.cells[k] += 1.0;
                self.largest[k] = self.largest[k].max(self.d[p][1]);
            }
        }
        self.mass = self.shells(fz);
    }
    fn row(&self, t: f64) -> String {
        let sum = |a: &[f64; 10]| a.iter().sum::<f64>();
        let mut v = vec![t, sum(&self.mass), sum(&self.flux)];
        v.extend(self.reset.iter().map(sum));
        v.extend(self.cells);
        v.extend(self.largest);
        for a in [&self.mass, &self.flux, &self.reset[0], &self.reset[1], &self.reset[2]] {
            v.extend(a);
        }
        v.iter().map(|x| format!("{x:.12e}")).collect::<Vec<_>>().join(" ")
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
    let known = ["h", "half", "t", "every", "profile", "courant", "bc", "kappa1", "ko", "eta", "lapse", "shift", "form", "rec", "riemann", "atm", "mode", "entropy", "ck", "sym", "recovery", "thr"];
    for a in &args[1..] {
        assert!(a.split_once('=').is_some_and(|(k, _)| known.contains(&k)), "unknown argument {a}");
    }
    let get = |k: &str, d: &str| args[1..].iter().rev().find_map(|a| a.strip_prefix(&format!("{k}=")).map(String::from)).unwrap_or(d.to_string());
    let num = |k: &str, d: &str| get(k, d).parse::<f64>().unwrap_or_else(|_| panic!("{k}: a number"));
    let (h, half, t_end) = (num("h", "0.5"), num("half", "24"), num("t", "1000"));
    let octant = get("sym", "octant") == "octant";
    let nh = (half / h).round() as usize;
    let (n, c) = if octant { (nh + 1 + G, G) } else { (2 * nh + 1, nh) };
    let shift = (c as f64 - (n - 1) as f64 / 2.0) * h; // the star's centre in the library's (grid-centred) coordinates
    let place = |x: [f64; 3]| x.map(|x| x - shift);
    let dt = num("courant", "0.25") * h;
    let tov = Tov::solve(K, 2.0, 1.28e-3);
    let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
    let bc = get("bc", "1");
    match bc.as_str() {
        _ if octant => g.set_prescribed_boundary(true),
        "none" => {}
        "fixed" => g.set_prescribed_boundary(true),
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
    let opts = FluidOptions::new(GammaLaw { gamma: 2.0 }, num("atm", "1e-10")).with_reconstruction(rec).with_riemann(rie).with_failed_recovery(match get("recovery", "keep_density").as_str() {
        "atmosphere" => FailedRecovery::Atmosphere,
        "keep_density" => FailedRecovery::KeepDensity,
        r => panic!("recovery {r}"),
    });
    let opts = opts.with_atmosphere(Atmosphere { threshold: num("thr", "100"), ..opts.atmosphere });
    let fluid = Fluid3d::new(&g, opts, |x| tov.at(place(x)).1);
    let mut p = Z4cParams::default().with_damping(num("kappa1", "0.02"), 0.0);
    p = p.with_formulation(Formulation::parse(&get("form", "z4c")).expect("form"));
    p = p.with_lapse(Lapse::parse(&get("lapse", "1+log")).expect("lapse"));
    p = p.with_shift(match get("shift", "driver").as_str() {
        "driver" => Shift::gamma_driver(num("eta", "2")),
        "frozen" => Shift::Frozen,
        s => panic!("shift {s}"),
    });
    let mut fz = FluidZ4c { grid: g, fluid, params: p, eps_ko: num("ko", "0.1") };
    let (mode, entropy, ck_min) = (get("mode", "coupled"), get("entropy", "0") == "1", num("ck", "10"));
    let steps = (t_end / dt).round() as usize;
    let every = ((num("every", "1") / dt).round() as usize).max(1);
    let prof = ((num("profile", "25") / dt).round() as usize).max(1);
    let oct = octant.then(|| {
        mirror(fz.grid.raw_mut(), n, Z4C_FIELDS, &[Z_GAM, Z_BETA], &[Z_GT, Z_AT]);
        let bc = match bc.as_str() {
            "none" => Bc::Plain,
            "fixed" => Bc::Fixed,
            "exact" => Bc::Exact(fz.grid.raw().to_vec()),
            p => Bc::NewRad(p.parse().expect("bc")),
        };
        Octant { bc, n, h }
    });
    let (ftxt, fprof, fck) = (format!("{out}.txt"), format!("{out}.prof"), format!("{out}.ck"));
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
        std::fs::write(&ftxt, format!("# {} n={n}\n# t rho_c alpha_c K_c chi_c Theta_c p/(K rho^2)_c rest_mass <p/(K rho^2)>_D E_kin Theta_max H_rms(r<7) H_rms(9..18) M_rms(r<18)\n", args.join(" "))).unwrap();
        std::fs::write(&fprof, []).unwrap();
    }
    let fbud = format!("{out}.bud");
    if first == 0 {
        std::fs::write(&fbud, format!("# shells to r = {SHELLS:?}\n# t M flux floor tau other cells(3) largest_D(3) then per shell: M flux floor tau other\n")).unwrap();
    }
    let mut bf = std::fs::OpenOptions::new().append(true).open(&fbud).unwrap();
    let mut budget = Budget::new(&fz, h);
    let mut txt = std::fs::OpenOptions::new().append(true).open(&ftxt).unwrap();
    let mut pf = std::fs::OpenOptions::new().append(true).open(&fprof).unwrap();
    if mode == "matter" {
        fz.grid.set_source(Some(std::sync::Arc::new(fz.fluid.stress_energy())));
    }
    let (start, mut last) = (std::time::Instant::now(), std::time::Instant::now());
    for s in first..=steps {
        let t = s as f64 * dt;
        if s % every == 0 && oct.is_some() {
            writeln!(bf, "{}", budget.row(t)).unwrap();
        }
        if s % every == 0 && (s > first || s == 0) {
            let (q, u) = (&fz.fluid.q, &fz.fluid.u);
            let i = (c * n + c) * n + c;
            let ge = |f: usize| fz.grid.get(c, c, c, f);
            let (mut md, mut sd, mut ek) = (0.0, 0.0, 0.0);
            let mut m0 = 0.0;
            // an octant: each point's share of its cell, times 8
            let wt = |i: usize| if !octant || i > G { 1.0 } else if i == G { 0.5 } else { 0.0 };
            for (p, (q, u)) in q.iter().zip(u).enumerate() {
                let w = wt(p / (n * n)) * wt(p / n % n) * wt(p % n) * if octant { 8.0 } else { 1.0 };
                m0 += w * u[0];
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
                "{t:.4} {:.10e} {:.10e} {:.4e} {:.10e} {:.4e} {:.10e} {:.10e} {:.10e} {:.4e} {th:.4e} {:.4e} {:.4e} {:.4e}",
                q[i][0], ge(Z_ALPHA), ge(Z_KHAT) + 2.0 * ge(Z_THETA), ge(Z_CHI), ge(Z_THETA), q[i][4] / (K * q[i][0] * q[i][0]), m0 * h * h * h, sd / md, ek * h * h * h,
                a.hamiltonian_rms, b.hamiltonian_rms, all.momentum_rms
            )
            .unwrap();
        }
        if s % prof == 0 && (s > first || s == 0) {
            let mut v = vec![t];
            for ix in c..n {
                let i = (ix * n + c) * n + c;
                v.extend_from_slice(&fz.grid.raw()[i * Z4C_FIELDS..(i + 1) * Z4C_FIELDS]);
                v.extend_from_slice(&fz.fluid.q[i]);
            }
            pf.write_all(&v.iter().flat_map(|x| x.to_le_bytes()).collect::<Vec<u8>>()).unwrap();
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
                m if oct.is_some() => oct.as_ref().unwrap().step(&mut fz, m, dt, &mut budget).unwrap_or_else(|e| panic!("t = {t}: {e}")),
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
