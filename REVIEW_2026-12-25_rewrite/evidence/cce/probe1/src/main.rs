#![allow(dead_code, unused_imports, clippy::all)]
mod cce; mod jets;
use cce::complex::C64; use cce::evolve::*; use cce::swsh::{Grid, mode_index}; use cce::worldtube::*; use cce::analytic::*;
use std::sync::Arc; use std::time::Instant;

// ---- Robinson-Trautman: exact, nonlinear, radiating
const LW: usize = 12;
struct Rt { m: f64, h: f64, u0: f64, a: Vec<[f64; LW + 1]>, da: Vec<[f64; LW + 1]>, ia: Vec<[f64; LW + 1]> }
fn leg(c: f64) -> [[f64; LW + 1]; 3] { let mut p = [[0.0; LW + 1]; 3]; p[0][0] = 1.0; p[0][1] = c; p[1][1] = 1.0; for l in 2..=LW { let f = (2 * l - 1) as f64; p[0][l] = (f * c * p[0][l - 1] - (l - 1) as f64 * p[0][l - 2]) / l as f64; p[1][l] = p[1][l - 2] + f * p[0][l - 1]; p[2][l] = p[2][l - 2] + f * p[1][l - 1]; } p }
fn dot(a: &[f64; LW + 1], b: &[f64; LW + 1]) -> f64 { a.iter().zip(b).map(|(x, y)| x * y).sum() }
impl Rt {
    fn new(m: f64, u0: f64, u1: f64, start: [f64; LW + 1]) -> Rt {
        let (x, w) = numerical_relativity::analysis::sphere::gauss_legendre(40); let p: Vec<_> = x.iter().map(|&c| leg(c)[0]).collect();
        let proj = |f: &dyn Fn(usize) -> f64| -> [f64; LW + 1] { std::array::from_fn(|l| (l as f64 + 0.5) * (0..40).map(|i| w[i] * p[i][l] * f(i)).sum::<f64>()) };
        let lap = |b: &[f64; LW + 1]| -> [f64; LW + 1] { std::array::from_fn(|l| -((l * (l + 1)) as f64) * b[l]) };
        let rhs = |a: &[f64; LW + 1]| -> [f64; LW + 1] { let v: Vec<f64> = p.iter().map(|q| dot(a, q)).collect(); let ln = lap(&proj(&|i| v[i].ln())); let k = lap(&proj(&|i| v[i] * v[i] * (1.0 + dot(&ln, &p[i])))); proj(&|i| -v[i].powi(3) * dot(&k, &p[i]) / (12.0 * m)) };
        let h = 1.2e-3 * m; let n = ((u1 - u0) / h).ceil() as usize + 8; let mut s = start; let mut ia = [0.0; LW + 1]; let mut o = Rt { m, h, u0, a: vec![], da: vec![], ia: vec![] };
        let ax = |a: &[f64; LW + 1], b: &[f64; LW + 1], f: f64| -> [f64; LW + 1] { std::array::from_fn(|l| a[l] + f * b[l]) };
        for _ in 0..n { let k1 = rhs(&s); o.a.push(s); o.da.push(k1); o.ia.push(ia); let s2 = ax(&s, &k1, 0.5 * h); let k2 = rhs(&s2); let s3 = ax(&s, &k2, 0.5 * h); let k3 = rhs(&s3); let s4 = ax(&s, &k3, h); let k4 = rhs(&s4);
            for l in 0..=LW { ia[l] += h / 6.0 * (s[l] + 2.0 * (s2[l] + s3[l]) + s4[l]); s[l] += h / 6.0 * (k1[l] + 2.0 * (k2[l] + k3[l]) + k4[l]); } }
        o }
    fn at(&self, v: &[[f64; LW + 1]], u: f64) -> [f64; LW + 1] { let s = (u - self.u0) / self.h; let i = (s.floor() as i64 - 2).clamp(0, v.len() as i64 - 6) as usize; let x = s - i as f64; let mut o = [0.0; LW + 1];
        for a in 0..6 { let mut w = 1.0; for b in 0..6 { if a != b { w *= (x - b as f64) / (a as f64 - b as f64); } } for l in 0..=LW { o[l] += w * v[i + a][l]; } } o }
    fn metric(&self, t: f64, x: [f64; 3]) -> [[f64; 4]; 4] {
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt(); let n = [x[0] / r, x[1] / r, x[2] / r]; let (u, c) = (t - r, n[2]); let p = leg(c); let a = self.at(&self.a, u);
        let (w, wc, wcc, wu) = (dot(&a, &p[0]), dot(&a, &p[1]), dot(&a, &p[2]), dot(&self.at(&self.da, u), &p[0])); let (f1, f2) = (wc / w, wcc / w - (wc / w).powi(2));
        let k = w * w * (1.0 + (1.0 - c * c) * f2 - 2.0 * c * f1); let f = k - 2.0 * r * wu / w - 2.0 * self.m / r; let mut g = [[0.0; 4]; 4]; g[0][0] = -f;
        for i in 0..3 { g[0][i + 1] = (f - 1.0) * n[i]; g[i + 1][0] = g[0][i + 1]; for j in 0..3 { g[i + 1][j + 1] = (2.0 - f) * n[i] * n[j] + ((if i == j { 1.0 } else { 0.0 }) - n[i] * n[j]) / (w * w); } } g }
    /// news and strain at inertial time ui (ui = t0 on the cut u = us) and polar angle: N = s^2 W''/W, h = s^2 T''
    fn scri(&self, us: f64, t0: f64, ui: f64, c: f64) -> (f64, f64) { let p = leg(c); let i0 = self.at(&self.ia, us); let mut u = us + ui - t0;
        for _ in 0..60 { let i = self.at(&self.ia, u); let t: f64 = (0..=LW).map(|l| (i[l] - i0[l]) * p[0][l]).sum(); let w = dot(&self.at(&self.a, u), &p[0]); let d = (t - (ui - t0)) / w; u -= d; if d.abs() < 1e-13 { break; } }
        let (a, i) = (self.at(&self.a, u), self.at(&self.ia, u)); let s2 = 1.0 - c * c; (s2 * dot(&a, &p[2]) / dot(&a, &p[0]), s2 * (0..=LW).map(|l| (i[l] - i0[l]) * p[2][l]).sum::<f64>()) }
}
fn ricci_fd(met: &dyn Fn([f64; 4]) -> [[f64; 4]; 4], x: [f64; 4], h: f64) -> f64 {
    let c = [(-4.0, 1.0 / 280.0), (-3.0, -4.0 / 105.0), (-2.0, 0.2), (-1.0, -0.8), (1.0, 0.8), (2.0, -0.2), (3.0, 4.0 / 105.0), (4.0, -1.0 / 280.0)];
    let mut g = [[jets::T::c(0.0); 4]; 4]; let g0 = met(x); for a in 0..4 { for b in 0..4 { g[a][b].v = g0[a][b]; } }
    for i in 0..4 { for &(s, w) in &c { let mut y = x; y[i] += s * h; let m = met(y); for a in 0..4 { for b in 0..4 { g[a][b].d[i] += w * m[a][b] / h; } } for j in 0..4 { for &(s2, w2) in &c { let mut z = y; z[j] += s2 * h; let m = met(z); for a in 0..4 { for b in 0..4 { g[a][b].h[i][j] += w * w2 * m[a][b] / (h * h); } } } } } }
    jets::ricci(&g).iter().flatten().fold(0.0, |a, b| a.max(b.abs()))
}
fn rt(amp: f64, wob: f64, rot: f64, list: &[(usize, usize, f64)], t_end: f64) {
    let (m, rad) = (2.0, 12.0); let mut s = [0.0; LW + 1]; s[0] = 1.0; s[2] = amp; s[3] = 0.4 * amp; let r = Arc::new(Rt::new(m, -rad - 1.0, t_end - rad + 1.0, s));
    let r1 = r.clone(); let rv = ricci_fd(&|x| r1.metric(x[0], [x[1], x[2], x[3]]), [1.0, 3.0, 5.0, 9.5], 0.03); println!("RT, W = 1 + {amp} P2 + {:.3} P3, m = {m}: largest |Ricci| of my metric by differences {rv:.1e}", 0.4 * amp);
    for &(l, n, dt) in list {
        let r2 = r.clone(); let per = 8.0;
        let metric = move |t: f64, x: [f64; 3]| { let w = std::f64::consts::PI / per; let on = t > 0.0 && t < per; let (sn, cs) = (w * t).sin_cos();
            let (d, dd) = if on { (wob * sn.powi(4), 4.0 * wob * w * cs * sn.powi(3)) } else { (0.0, 0.0) }; let (q, dq) = if on { (rot * sn.powi(4), 4.0 * rot * w * cs * sn.powi(3)) } else { (0.0, 0.0) };
            let y0 = [x[0] + d, x[1], x[2]]; let (sq, cq) = q.sin_cos(); let y = [cq * y0[0] - sq * y0[2], y0[1], sq * y0[0] + cq * y0[2]]; // displaced along x, then turned about y
            let g = r2.metric(t, y); let mut la = [[0.0; 4]; 4]; la[0][0] = 1.0; let ro = [[cq, 0.0, -sq], [0.0, 1.0, 0.0], [sq, 0.0, cq]]; let v = [-dq * y[2] + cq * dd, 0.0, dq * y[0] + sq * dd];
            for i in 0..3 { la[i + 1][0] = v[i]; for j in 0..3 { la[i + 1][j + 1] = ro[i][j]; } }
            let mut gp = [[0.0; 4]; 4]; for a in 0..4 { for b in 0..4 { for c in 0..4 { for e in 0..4 { gp[a][b] += la[c][a] * la[e][b] * g[c][e]; } } } } adm_from_4metric(&gp) };
        let src = AnalyticWorldtube { radius: rad, metric: Box::new(metric), t_range: (0.0, t_end + 0.2), fd: 0.01 };
        let clock = Instant::now(); let mut c = Cce::new(CceParams::new(l, n, dt, 0.0, t_end), &src).unwrap(); let sm = match c.run() { Ok(s) => s, Err(e) => { println!("  l_max {l}: {e}"); continue } };
        let (mut en, mut eh, mut sn, mut sh, mut dr, mut jm, mut e4) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64, 0.0f64); let g = &c.grid;
        for (k, s) in sm.iter().enumerate() { let mut d = vec![C64::ZERO; g.size()]; dr = dr.max(s.drift);
            for p in 0..g.size() { let (nx, hx) = r.scri(-rad, 0.0, s.u_inertial[p], g.theta[p].cos()); d[p] = s.news[p] - nx; eh = eh.max((s.strain[p] - hx).abs()); sn = sn.max(nx.abs()); sh = sh.max(hx.abs()); en = en.max(d[p].abs()); e4 = e4.max((s.news[p] + s.psi4_integral[p]).abs()); } let _ = k; }
        jm = jm.max(c.state.j.iter().fold(0.0, |a, b| a.max(b.abs())));
        println!("  shift {wob}, turn {rot}: l_max {l}, radial {n}, du {dt}: news error {en:.2e} of {sn:.2e}, strain error {eh:.2e} of {sh:.2e}; |N + B| {e4:.1e}; J on the sphere off the data by {dr:.1e} (|J| at the end {jm:.1e}); {:.0} s", clock.elapsed().as_secs_f64());
    }
}

// ---- noise in the record
fn noisy(rad: f64, l_rec: usize, delta: f64, eps: f64, t_end: f64, band: (f64, f64)) -> ModalWorldtube {
    let base = schwarzschild(1.0, 0.0);
    let metric: Box<AdmFn> = Box::new(move |t, x| { // static radial deformation x (1 + eps F), F = K4 + z^2/r^2 - 1/3: pure gauge
        let r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2]; let q4 = x[0].powi(4) + x[1].powi(4) + x[2].powi(4); let f = q4 / (r2 * r2) - 0.6 + x[2] * x[2] / r2 - 1.0 / 3.0;
        let df: [f64; 3] = std::array::from_fn(|j| 4.0 * x[j].powi(3) / (r2 * r2) - 4.0 * q4 * x[j] / (r2 * r2 * r2) + (if j == 2 { 2.0 * x[2] / r2 } else { 0.0 }) - 2.0 * x[2] * x[2] * x[j] / (r2 * r2));
        let (gam, al, be) = base(t, std::array::from_fn(|i| x[i] * (1.0 + eps * f))); let ix = [[0, 1, 2], [1, 3, 4], [2, 4, 5]]; let lo: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| gam[ix[i][j]] * be[j]).sum()); let mut g = [[0.0; 4]; 4]; g[0][0] = -al * al + (0..3).map(|i| lo[i] * be[i]).sum::<f64>();
        for i in 0..3 { g[0][i + 1] = lo[i]; g[i + 1][0] = lo[i]; for j in 0..3 { g[i + 1][j + 1] = gam[ix[i][j]]; } }
        let mut la = [[0.0; 4]; 4]; la[0][0] = 1.0; for i in 0..3 { for j in 0..3 { la[i + 1][j + 1] = (if i == j { 1.0 + eps * f } else { 0.0 }) + x[i] * eps * df[j]; } }
        let mut gp = [[0.0; 4]; 4]; for a in 0..4 { for b in 0..4 { for c in 0..4 { for e in 0..4 { gp[a][b] += la[c][a] * la[e][b] * g[c][e]; } } } } adm_from_4metric(&gp) });
    let src = AnalyticWorldtube { radius: rad, metric, t_range: (0.0, 1.0), fd: 0.01 }; let row0 = src.record_row(0.5, &Grid::new(l_rec)); let nv = values_per_function(l_rec);
    let mut g = jets::Rng(88172645463325252); let mut mo = Vec::new(); // (index, amplitude, omega, phase)
    for f in 0..12 { let mut k = f * nv; for l in 0..=l_rec { for m in 0..=l { for part in 0..2 { let om = band.0 + (band.1 - band.0) * g.f().abs(); let a = delta * g.f() / ((2 * l + 1) as f64).sqrt() * if f >= 6 { om } else { 1.0 }; if l >= 2 && !(m == 0 && part == 1) { mo.push((k, a, om, 3.2 * g.f())); } k += 1; } } } }
    let times: Vec<f64> = (0..=((t_end / 0.5).ceil() as usize + 2)).map(|i| i as f64 * 0.5).collect();
    let rows = times.iter().map(|t| { let q = (t / 10.0).min(1.0); let ramp = q * q * q * (10.0 - 15.0 * q + 6.0 * q * q); let mut r = row0.clone(); for (k, a, o, p) in &mo { r[*k] += a * ramp * (o * t + p).cos(); } r }).collect(); // switched on smoothly: clean first hypersurface, no constant part
    ModalWorldtube { radius: rad, l_max: l_rec, times, rows, order: 8 }
}
#[derive(Clone)] struct Case { name: String, l_max: usize, n: usize, dt: f64, filter: bool, l_filter: Option<usize>, kappa: f64 }
fn noise(rad: f64, l_rec: usize, delta: f64, eps: f64, t_end: f64, band: (f64, f64), cases: &[Case]) {
    println!("R {rad}, record to l = {l_rec}, noise {delta:e} per l in gamma and dr gamma at omega {band:?}, static deformation {eps}, to {t_end}");
    let mut old: Option<(String, ScriModes)> = None; let md = mode_list(4);
    for q in cases {
        let mut wt = noisy(rad, l_rec, delta, eps, t_end, band); let mut p = CceParams::new(q.l_max, q.n, q.dt, 0.0, t_end); p.filter_state = q.filter; if let Some(l) = q.l_filter { p.l_filter = l; } wt.truncate(p.l_filter);
        cce::evolve::KAPPA.store(q.kappa.to_bits(), std::sync::atomic::Ordering::Relaxed); let clock = Instant::now(); let mut c = Cce::new(p, &wt).unwrap(); let (mut sm, mut end) = (Vec::new(), String::new()); let mut dg: Vec<[f64; 4]> = Vec::new(); let lf = q.l_filter.unwrap_or(q.l_max - 2);
        while c.time() < t_end - 1e-6 { match c.step() { Ok(s) => { let g = &c.grid; let na = g.size(); let jw = g.forward(2, &c.state.j[..na]); let e = |l0: usize, l1: usize| (l0 * l0..(l1 + 1) * (l1 + 1)).map(|k| jw[k].abs().powi(2)).sum::<f64>().sqrt();
            let dist = (0..na).map(|p| { let (st, ct) = g.theta[p].sin_cos(); let n = [st * g.phi[p].cos(), st * g.phi[p].sin(), ct]; (0..3).map(|i| (c.state.x[p][i] - n[i]).powi(2)).sum::<f64>().sqrt() }).fold(0.0, f64::max);
            dg.push([s.u, dist, e(lf - 1, lf), e(2, lf)]); sm.push(s) }, Err(e) => { end = e; break } } }
        let m = scri_modes(&c.grid, &sm, 0.25, 4, 8); let win = |f: &dyn Fn(usize) -> f64, len: usize| -> String { (0..5).map(|w| { let (a, b) = (w as f64 * t_end / 5.0, (w + 1) as f64 * t_end / 5.0); format!("{:.1e}", (0..len).filter(|i| m.u[*i] >= a && m.u[*i] < b).map(|i| f(i)).fold(0.0, f64::max)) }).collect::<Vec<_>>().join(" ") };
        let mx = |v: &Vec<C64>| v.iter().map(|x| x.abs()).fold(0.0, f64::max); let dr: Vec<String> = (0..5).map(|w| format!("{:.1e}", sm.iter().filter(|s| s.u >= w as f64 * t_end / 5.0 && s.u < (w + 1) as f64 * t_end / 5.0).map(|s| s.drift).fold(0.0, f64::max))).collect();
        println!("{}: {:.0} s {end}\n   |h| {} | |N| {} | J off the data {}", q.name, clock.elapsed().as_secs_f64(), win(&|i| mx(&m.strain[i]), m.u.len()), win(&|i| mx(&m.news[i]), m.u.len()), dr.join(" "));
        let w4 = |k: usize| (0..5).map(|w| format!("{:.1e}", dg.iter().filter(|s| s[0] >= w as f64 * t_end / 5.0 && s[0] < (w + 1) as f64 * t_end / 5.0).map(|s| s[k]).fold(0.0, f64::max))).collect::<Vec<_>>().join(" ");
        println!("   angles moved by {} | J on the sphere: top two l kept {} | all l {}", w4(1), w4(2), w4(3));
        if let Some((n0, o)) = &old { let len = m.u.len().min(o.u.len()); let df = |a: &Vec<C64>, b: &Vec<C64>| a.iter().zip(b).map(|(x, y)| (*x - *y).abs()).fold(0.0, f64::max);
            println!("   against {n0}: |dh| {} | |dN| {}", win(&|i| if i < len { df(&m.strain[i], &o.strain[i]) } else { 0.0 }, len), win(&|i| if i < len { df(&m.news[i], &o.news[i]) } else { 0.0 }, len));
            if len > 0 { let (k, _) = (0..md.len()).map(|k| (k, (m.strain[len - 1][k] - o.strain[len - 1][k]).abs())).fold((0, 0.0), |a, b| if b.1 > a.1 { b } else { a }); println!("   largest strain difference at the end in {:?}", md[k]); } }
        if old.is_none() { old = Some((q.name.clone(), m)); } // the first case is the reference
    }
}
fn cli() {
    use numerical_relativity::cce as real; use numerical_relativity::run::output::RunOutput; std::panic::set_hook(Box::new(|_| {}));
    let dir = std::env::temp_dir().join(format!("cce_probe_{}", std::process::id())); std::fs::create_dir_all(&dir).unwrap(); let f = dir.join("run.h5"); let f = f.to_str().unwrap();
    let src = AnalyticWorldtube { radius: 30.0, metric: schwarzschild(1.0, 0.0), t_range: (0.0, 1.0), fd: 0.01 }; let row0 = src.record_row(0.5, &Grid::new(6)); let mut o = RunOutput::new(); let cols = real::worldtube::columns(6);
    o.declare("cce_worldtube", &cols.iter().map(String::as_str).collect::<Vec<_>>()); o.set_attr("cce_worldtube.radius", "30"); for i in 0..=20 { let mut r = vec![0.5 * i as f64]; r.extend(&row0); o.push("cce_worldtube", &r); } o.write(std::path::Path::new(f)).unwrap();
    for extra in [vec![], vec!["--radius", "50"], vec!["--l-max", "1"], vec!["--radial", "1"], vec!["--l-out", "0"], vec!["--l-out", "1"]] {
        let out = dir.join("o.h5"); let _ = std::fs::remove_file(&out); let mut a: Vec<String> = [f, "--dt", "0.5", "--out", out.to_str().unwrap()].iter().map(|s| s.to_string()).collect(); if !extra.contains(&"--l-max") { a.extend(["--l-max".into(), "8".into()]); } a.extend(extra.iter().map(|s| s.to_string()));
        let r = std::panic::catch_unwind(|| real::cli::run(&a)); let big = |n: &str| RunOutput::read(&out).ok().and_then(|x| x.series(n).map(|s| s.rows.iter().flat_map(|r| r[1..].iter()).fold(0.0f64, |a, b| a.max(b.abs())))).unwrap_or(f64::NAN);
        println!("RESULT {extra:?}: {} | file written: {} | largest strain {:.2e}, news {:.2e}", match &r { Ok(Ok(())) => "ok".to_string(), Ok(Err(e)) => format!("error: {e}"), Err(_) => "PANIC".into() }, out.exists(), big("strain"), big("news"));
    }
    let _ = std::fs::remove_dir_all(&dir);
}
fn timing() {
    for l in [12usize, 24] { let wt = noisy(15.0, 8, 0.0, 0.0, 4.0, (1.0, 1.1)); let mut c = Cce::new(CceParams::new(l, 12, 0.2, 0.0, 4.0), &wt).unwrap(); let n = if l == 12 { 4 } else { 1 };
        let t = Instant::now(); for _ in 0..n { c.step().unwrap(); } let step = t.elapsed().as_secs_f64() / n as f64; let g = &c.grid; let f: Vec<C64> = c.state.j[..g.size()].to_vec();
        let t = Instant::now(); for s in 0..3 { std::hint::black_box(cce::swsh::Interpolator::new(s, l, &g.theta, &g.phi)); } let ip = t.elapsed().as_secs_f64(); let t = Instant::now(); for _ in 0..12 { std::hint::black_box(g.eths(2, &[-1], &f)); } let vol = t.elapsed().as_secs_f64();
        let t = Instant::now(); let sl = wt.slice(0.3, g); let ts = t.elapsed().as_secs_f64(); let t = Instant::now(); std::hint::black_box(cce::boundary::bondi_boundary(g, &sl)); let bb = t.elapsed().as_secs_f64();
        println!("l_max {l}, 12 radial, one thread: step {step:.2} s (4 right-hand sides); per right-hand side: 3 interpolation tables {:.0} ms, one volume derivative {:.1} ms (28 of them: {:.0} ms), slice {:.1} ms, boundary values {:.1} ms", ip * 1e3, vol * 1e3, 28.0 * vol * 1e3, ts * 1e3, bb * 1e3); }
}
fn main() {
    let a: Vec<String> = std::env::args().collect(); let f = |i: usize, d: f64| a.get(i).and_then(|x| x.parse().ok()).unwrap_or(d);
    match a.get(1).map(String::as_str) {
        Some("eq") => jets::run(), Some("cli") => cli(), Some("timing") => timing(),
        Some("rt") => rt(f(2, 0.1), f(3, 1.0), f(4, 0.0), &[(10, 10, 0.1), (10, 10, 0.05), (14, 12, 0.05)], f(5, 10.0)),
        Some("noise") => { let (rad, lr, de, ep, te) = (f(2, 10.0), f(3, 6.0) as usize, f(4, 1e-4), f(5, 0.0), f(6, 100.0)); let band = (f(7, 0.9), f(8, 1.4));
            let cs: Vec<Case> = a[9..].iter().map(|s| { let v: Vec<&str> = s.split(':').collect(); Case { name: format!("l_max {} radial {} du {} filter {} {} relax {}", v[0], v[1], v[2], v[3], v.get(4).unwrap_or(&""), v.get(5).unwrap_or(&"0")), l_max: v[0].parse().unwrap(), n: v[1].parse().unwrap(), dt: v[2].parse().unwrap(), filter: v[3] == "on", l_filter: v.get(4).map(|x| x.parse().unwrap()), kappa: v.get(5).map(|x| x.parse().unwrap()).unwrap_or(0.0) } }).collect(); noise(rad, lr, de, ep, te, band, &cs) }
        _ => println!("eq | cli | timing | rt AMP SHIFT TURN T | noise R LREC DELTA EPS T W0 W1 lmax:n:dt:on|off[:lfilter] ...") }
}
