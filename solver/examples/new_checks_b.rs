//! The programs of `verification/new-checks-0.16b` that need no graphics card: they print numbers and judge nothing (that is `judge.py`).
//!
//!     new_checks_b diagonal FORMULATION AMPLITUDE RHO T_END EVERY   # gauge wave along the grid's diagonal (check 3)
//!     new_checks_b axis FORMULATION AMPLITUDE RHO T_END EVERY       # the same wave length along x, for comparison (check 3)
//!     new_checks_b trumpet FOLDER NAME                              # points of the finest box from a run's `fields` and `track` output (check 7)
//!     new_checks_b robinson A L_MAX DT T_END [SWITCH]               # Robinson-Trautman waves at null infinity (check 10); w0 to w7: `verification/cce-rounding-0.20`
//!     new_checks_b round-trip L_MAX                                 # what the filters of the characteristic evolution add to a field by rounding
//!     new_checks_b binary FILE RADIUS L_MAX L_FILTER T_START T_END replace|remove   # a run's recorded sphere evolved with either form of the state's filter
//!     new_checks_b robinson-start A L_MAX                           # only the worldtube data on the first slice against the exact Bondi values
use roemer_core::cce::{
    boundary::{CartesianWorldtube, bondi_boundary},
    cli::{pick_series, start_time},
    complex::C64,
    evolve::{Cce, CceParams, StateFilter, StateUpdate, WorldtubeSource},
    swsh::{Grid, eth_coefficients, ethbar_coefficients, mode_index},
    worldtube::ModalWorldtube,
};
use roemer_core::run::output::RunOutput;
use roemer_core::spacetime::testbeds::{Testbed, TestbedGauge};
use roemer_core::spacetime::z4c::{Formulation, Z_CHI, Z_GT};
use roemer_core::spacetime::z4c_grid::Z4cGrid;
use std::f64::consts::PI;
use std::path::Path;

// --- check 3: the gauge wave --------------------------------------------------------------------------------------

/// ds² = H(−dt² + dn²) + the rest flat, H = 1 + A sin(2π(n·x − t)/d), as (γ_ij, K_ij, α, β^i): along the diagonal n = (1, 1, 0)/√2 with
/// d = 1/√2 (one period per side of the box along x and along y), or along x with d = 1.
type Adm = ([f64; 6], [f64; 6], f64, [f64; 3]);

fn wave(diagonal: bool, a: f64, x: [f64; 3], t: f64) -> Adm {
    let (n, d) = if diagonal {
        ([0.5f64.sqrt(), 0.5f64.sqrt()], 0.5f64.sqrt())
    } else {
        ([1.0, 0.0], 1.0)
    };
    let phase = 2.0 * PI * (n[0] * x[0] + n[1] * x[1] - t) / d;
    let h = 1.0 + a * phase.sin();
    let k = PI * a / d * phase.cos() / h.sqrt();
    let g = [
        1.0 + (h - 1.0) * n[0] * n[0],
        (h - 1.0) * n[0] * n[1],
        0.0,
        1.0 + (h - 1.0) * n[1] * n[1],
        0.0,
        1.0,
    ];
    (
        g,
        [
            k * n[0] * n[0],
            k * n[0] * n[1],
            0.0,
            k * n[1] * n[1],
            0.0,
            0.0,
        ],
        h.sqrt(),
        [0.0; 3],
    )
}

fn gauge_wave(diagonal: bool, a: &[String]) {
    let formulation = match a[0].as_str() {
        "z4c" => Formulation::Z4c,
        "ccz4" => Formulation::Ccz4,
        f => panic!("formulation {f}"),
    };
    let number = |i: usize| a[i].parse::<f64>().unwrap();
    let (amplitude, rho, t_end, every) = (number(1), number(2) as usize, number(3), number(4));
    let n = 50 * rho;
    let mut g = Z4cGrid::new_box([n, if diagonal { n } else { 1 }, 1], 1.0 / n as f64);
    g.fill_from_adm(|x| wave(diagonal, amplitude, x, 0.0));
    let params = Testbed::GaugeWave { amplitude }
        .params(1.0, TestbedGauge::Specified)
        .with_formulation(formulation);
    let dt = 0.25 / n as f64;
    let per_row = (every / dt).round() as usize;
    println!("t,rms_xx,max_xx,rms_xy,rms_yy,hamiltonian");
    let row = |g: &Z4cGrid, t: f64| {
        let [nx, ny, _] = g.dims();
        let (mut s, mut largest) = ([0.0f64; 3], 0.0f64);
        for ix in 0..nx {
            for iy in 0..ny {
                let (exact, chi) = (
                    wave(diagonal, amplitude, g.point(ix, iy, 0), t).0,
                    g.get(ix, iy, 0, Z_CHI),
                );
                for (q, c) in [0usize, 1, 3].into_iter().enumerate() {
                    let e = g.get(ix, iy, 0, Z_GT + c) / chi - exact[c];
                    s[q] += e * e;
                    if c == 0 {
                        largest = largest.max(e.abs());
                    }
                }
            }
        }
        let rms = s.map(|v| (v / (nx * ny) as f64).sqrt());
        println!(
            "{t},{:.10e},{largest:.10e},{:.10e},{:.10e},{:.6e}",
            rms[0],
            rms[1],
            rms[2],
            g.periodic_constraints().hamiltonian_linf
        );
        rms.iter().all(|v| v.is_finite())
    };
    row(&g, 0.0);
    for k in 1..=(t_end / every).round() as usize {
        (0..per_row).for_each(|_| g.step_rk4(dt, &params, 1.0));
        let t = (k * per_row) as f64 * dt;
        if !row(&g, t) {
            println!("# not finite at t = {t}");
            return;
        }
    }
}

// --- check 7: the points of the finest box ------------------------------------------------------------------------

/// Every output of the `fields` observer (one box, a plane): t, the point relative to the puncture (the `track` series at that time), and the fields.
fn trumpet(folder: &str, name: &str) {
    const FIELDS: [&str; 9] = [
        "alpha", "chi", "K", "gt_xx", "gt_xy", "gt_xz", "gt_yy", "gt_yz", "gt_zz",
    ];
    let dir = std::path::Path::new(folder);
    let o = RunOutput::read(&dir.join(format!("{name}.h5"))).unwrap();
    let of = |s: &str| o.series(s).unwrap_or_else(|| panic!("no series {s}"));
    let column = |s: &str, c: &str| {
        of(s)
            .columns
            .iter()
            .position(|x| x == c)
            .unwrap_or_else(|| panic!("series {s} has no column {c}: {:?}", of(s).columns))
    };
    let (track, blocks) = (of("track"), of("fields_blocks"));
    let at = |c: &str| column("fields_blocks", c);
    println!("t,x,y,z,{}", FIELDS.join(","));
    for (output, times) in of("fields").rows.iter().enumerate() {
        let t = times[0];
        let hole = track
            .rows
            .iter()
            .min_by(|a, b| (a[0] - t).abs().total_cmp(&(b[0] - t).abs()))
            .unwrap();
        assert!(
            (hole[0] - t).abs() < 1e-6,
            "no position of the puncture at t = {t}"
        );
        let mine: Vec<&Vec<f64>> = blocks
            .rows
            .iter()
            .filter(|r| r[at("output")] as usize == output)
            .collect();
        assert_eq!(mine.len(), 1, "one box expected in output {output}");
        let b = mine[0];
        let file =
            hdf5_pure::File::open(dir.join(format!("{name}_fields/{output:06}.h5"))).unwrap();
        let group = format!(
            "level{}_box{}",
            b[at("level")] as usize,
            b[at("box")] as usize
        );
        let data: Vec<Vec<f64>> = FIELDS
            .iter()
            .map(|f| {
                file.dataset(&format!("{group}/{f}"))
                    .unwrap()
                    .read_f64()
                    .unwrap()
            })
            .collect();
        let (nx, ny, nz) = (
            b[at("nx")] as usize,
            b[at("ny")] as usize,
            b[at("nz")] as usize,
        );
        assert_eq!(data[0].len(), nx * ny * nz);
        for q in 0..data[0].len() {
            let i = [q % nx, (q / nx) % ny, q / (nx * ny)];
            let x: [f64; 3] = std::array::from_fn(|a| {
                b[at(["x0", "y0", "z0"][a])] + i[a] as f64 * b[at("dx")] - hole[a + 1]
            });
            println!(
                "{t},{:.10e},{:.10e},{:.10e},{}",
                x[0],
                x[1],
                x[2],
                data.iter()
                    .map(|d| format!("{:.12e}", d[q]))
                    .collect::<Vec<_>>()
                    .join(",")
            );
        }
    }
}

// --- check 10: Robinson-Trautman waves -----------------------------------------------------------------------------

/// The scalar ω(u, θ, φ) of a Robinson–Trautman spacetime of mass 1, as spin-0 coefficients up to l = `L` on an even grid of retarded times:
/// ∂_u ω = −(1/12)[ω⁴ ð²ð̄²ω − ω³ (ð²ω)(ð̄²ω)]. The factor 1/12 is not in Moxon et al. 2021, Eq. 55; without it their metric (Eqs. 53, 54) does not
/// solve Einstein's equations (`verification/new-checks-0.16b/reference/robinson_trautman.py`).
struct Scalar {
    u0: f64,
    du: f64,
    rows: Vec<Vec<C64>>,
    /// The coefficients of ∫ω du from `u0`.
    integral: Vec<Vec<C64>>,
}

const L: usize = 16;

impl Scalar {
    fn new(a: f64, u0: f64, u1: f64) -> Self {
        let grid = Grid::with_n_phi(26, 54);
        let nm = grid.n_modes();
        let mut w = vec![C64::ZERO; nm];
        w[0] = C64::real((4.0 * PI).sqrt());
        // real ω: a(l, −m) = (−1)^m conj a(l, m)
        for (l, m, v) in [
            (1usize, 0i64, C64::real(0.3)),
            (2, 0, C64::real(0.8)),
            (2, 1, C64::new(0.3, 0.2)),
            (2, 2, C64::new(0.6, -0.3)),
            (3, 1, C64::new(0.1, 0.1)),
            (3, 3, C64::new(0.15, 0.0)),
        ] {
            w[mode_index(l, m)] = v * a;
            if m > 0 {
                w[mode_index(l, -m)] = v.conj() * if m % 2 == 0 { a } else { -a };
            }
        }
        let rate = |c: &[C64]| -> Vec<C64> {
            let f = |ops: &[i8]| derivative(&grid, c, ops);
            let (v, d2, d4) = (f(&[]), f(&[1, 1]), f(&[-1, -1, 1, 1]));
            let r: Vec<C64> = (0..v.len())
                .map(|p| {
                    C64::real(
                        -(v[p].re.powi(4) * d4[p].re - v[p].re.powi(3) * d2[p].norm_sqr()) / 12.0,
                    )
                })
                .collect();
            let mut k = grid.forward(0, &r);
            k[(L + 1) * (L + 1)..]
                .iter_mut()
                .for_each(|z| *z = C64::ZERO);
            k
        };
        // the fastest mode decays as exp(−(l+2)!/(l−2)!/12 u), about 6000 at l = 16
        let (dt, keep) = (2e-4, 10usize);
        let add = |a: &[C64], b: &[C64], f: f64| -> Vec<C64> {
            a.iter().zip(b).map(|(x, y)| *x + *y * f).collect()
        };
        let (mut rows, mut integral, mut sum) = (
            vec![w.clone()],
            vec![vec![C64::ZERO; nm]],
            vec![C64::ZERO; nm],
        );
        let steps = ((u1 - u0) / dt).ceil() as usize;
        for s in 1..=steps.div_ceil(keep) * keep {
            let k1 = rate(&w);
            let w2 = add(&w, &k1, 0.5 * dt);
            let k2 = rate(&w2);
            let w3 = add(&w, &k2, 0.5 * dt);
            let k3 = rate(&w3);
            let w4 = add(&w, &k3, dt);
            let k4 = rate(&w4);
            for q in 0..nm {
                sum[q] += (w[q] + (w2[q] + w3[q]) * 2.0 + w4[q]) * (dt / 6.0);
                w[q] += (k1[q] + (k2[q] + k3[q]) * 2.0 + k4[q]) * (dt / 6.0);
            }
            if s % keep == 0 {
                rows.push(w.clone());
                integral.push(sum.clone());
            }
        }
        Self {
            u0,
            du: dt * keep as f64,
            rows,
            integral,
        }
    }

    /// The coefficients at retarded time u (10-point Lagrange) of `rows`, on the modes of a grid with `l_max`.
    fn at(&self, rows: &[Vec<C64>], u: f64, l_max: usize) -> Vec<C64> {
        let s = (u - self.u0) / self.du;
        let i = (s.floor() as isize - 4).clamp(0, rows.len() as isize - 10) as usize;
        let mut out = vec![C64::ZERO; (l_max + 1) * (l_max + 1)];
        for j in 0..10 {
            let w: f64 = (0..10)
                .filter(|&k| k != j)
                .map(|k| (s - (i + k) as f64) / (j as f64 - k as f64))
                .product();
            out.iter_mut()
                .zip(&rows[i + j])
                .for_each(|(o, v)| *o += *v * w);
        }
        out
    }
}

/// The function with spin-0 coefficients `a`, after the ð (1) and ð̄ (−1) of `ops`, at the points of `grid`.
fn derivative(grid: &Grid, a: &[C64], ops: &[i8]) -> Vec<C64> {
    let (mut a, mut spin) = (a.to_vec(), 0i64);
    for &o in ops {
        if o > 0 {
            eth_coefficients(spin, grid.l_max, &mut a);
        } else {
            ethbar_coefficients(spin, grid.l_max, &mut a);
        }
        spin += o as i64;
    }
    grid.inverse(spin, &a)
}

/// The metric of Moxon et al. 2021, Eqs. 53 and 54, on the sphere r = `radius` in Cartesian coordinates with t = u + r.
struct RobinsonTrautman {
    scalar: Scalar,
    radius: f64,
    fd: f64,
    t_range: (f64, f64),
}

impl RobinsonTrautman {
    /// (γ_ij, α, β^i) at every point of `grid` for retarded time u and radius r.
    fn metric(&self, grid: &Grid, u: f64, r: f64) -> Vec<[f64; 10]> {
        let c = self.scalar.at(&self.scalar.rows, u, grid.l_max);
        let (w, e, lap) = (
            derivative(grid, &c, &[]),
            derivative(grid, &c, &[1]),
            derivative(grid, &c, &[-1, 1]),
        );
        (0..grid.size())
            .map(|p| {
                let (st, ct, sp, cp) = (
                    grid.theta[p].sin(),
                    grid.theta[p].cos(),
                    grid.phi[p].sin(),
                    grid.phi[p].cos(),
                );
                let om = w[p].re;
                // ð = −∂_θ − (i/sin θ)∂_φ on a scalar: the gradient along the unit vectors e_θ, e_φ
                let grad = [-e[p].re, -e[p].im];
                let v = om + lap[p].re - 2.0 / (r * om * om);
                let g_uu = -v * om + grad[0] * grad[0] + grad[1] * grad[1];
                let n = [st * cp, st * sp, ct];
                let (et, ep) = ([ct * cp, ct * sp, -st], [-sp, cp, 0.0]);
                // u = t − r: du = dt − n·dx, dr = n·dx, r × (unit angular forms) = e·dx; g = g_uu du² − 2ω du dr − 2 (grad·e dx) du + r² dΩ²
                let form = |k: usize| -> [f64; 4] {
                    match k {
                        0 => [1.0, -n[0], -n[1], -n[2]],
                        1 => [0.0, n[0], n[1], n[2]],
                        2 => [0.0, et[0], et[1], et[2]],
                        _ => [0.0, ep[0], ep[1], ep[2]],
                    }
                };
                let (du, dr, dt, dp) = (form(0), form(1), form(2), form(3));
                let mut g = [[0.0; 4]; 4];
                for a in 0..4 {
                    for b in 0..4 {
                        let ang = |c: usize| grad[0] * dt[c] + grad[1] * dp[c];
                        g[a][b] = g_uu * du[a] * du[b]
                            - om * (du[a] * dr[b] + dr[a] * du[b])
                            - (du[a] * ang(b) + ang(a) * du[b])
                            + dt[a] * dt[b]
                            + dp[a] * dp[b];
                    }
                }
                let (gamma, alpha, beta) = roemer_core::cce::analytic::adm_from_4metric(&g);
                assert!(
                    alpha.is_finite() && alpha > 0.0,
                    "the slices t = const are not spacelike here: a smaller amplitude is needed"
                );
                [
                    gamma[0], gamma[1], gamma[2], gamma[3], gamma[4], gamma[5], alpha, beta[0],
                    beta[1], beta[2],
                ]
            })
            .collect()
    }
}

impl WorldtubeSource for RobinsonTrautman {
    fn time_range(&self) -> (f64, f64) {
        self.t_range
    }

    fn slice(&self, t: f64, grid: &Grid) -> CartesianWorldtube {
        const FD8: [f64; 4] = [4.0 / 5.0, -1.0 / 5.0, 4.0 / 105.0, -1.0 / 280.0];
        let (u, r) = (t - self.radius, self.radius);
        let v = self.metric(grid, u, r);
        let (mut dr, mut dt) = (vec![[0.0; 10]; v.len()], vec![[0.0; 10]; v.len()]);
        for (k, c) in FD8.iter().enumerate() {
            let h = (k + 1) as f64 * self.fd;
            let (rp, rm, tp, tm) = (
                self.metric(grid, u - h, r + h),
                self.metric(grid, u + h, r - h),
                self.metric(grid, u + h, r),
                self.metric(grid, u - h, r),
            );
            for p in 0..v.len() {
                for i in 0..10 {
                    dr[p][i] += c * (rp[p][i] - rm[p][i]) / self.fd;
                    dt[p][i] += c * (tp[p][i] - tm[p][i]) / self.fd;
                }
            }
        }
        let mut wt = CartesianWorldtube {
            radius: r,
            ..Default::default()
        };
        for p in 0..v.len() {
            wt.g.push(std::array::from_fn(|c| v[p][c]));
            wt.dr_g.push(std::array::from_fn(|c| dr[p][c]));
            wt.dt_g.push(std::array::from_fn(|c| dt[p][c]));
            wt.lapse.push(v[p][6]);
            wt.dr_lapse.push(dr[p][6]);
            wt.dt_lapse.push(dt[p][6]);
            wt.shift.push(std::array::from_fn(|i| v[p][7 + i]));
            wt.dr_shift.push(std::array::from_fn(|i| dr[p][7 + i]));
            wt.dt_shift.push(std::array::from_fn(|i| dt[p][7 + i]));
        }
        wt
    }
}

fn source(a: f64, t_end: f64) -> RobinsonTrautman {
    let radius = 15.0;
    // the solution starts 0.1 before the first slice, so that the differences in time and radius find data
    let scalar = Scalar::new(a, -radius - 0.1, t_end - radius + 0.1);
    RobinsonTrautman {
        scalar,
        radius,
        fd: 0.004,
        t_range: (0.0, t_end),
    }
}

fn robinson_start(a: f64, l_max: usize) {
    let (src, grid) = (source(a, 0.1), Grid::with_n_phi(l_max, 2 * l_max + 2));
    let b = bondi_boundary(&grid, &src.slice(0.0, &grid));
    let c = src.scalar.at(&src.scalar.rows, -src.radius, l_max);
    let (w, e, lap) = (
        derivative(&grid, &c, &[]),
        derivative(&grid, &c, &[1]),
        derivative(&grid, &c, &[-1, 1]),
    );
    let r = src.radius;
    let worst = |f: &dyn Fn(usize) -> f64| (0..grid.size()).map(f).fold(0.0f64, f64::max);
    println!(
        "omega between {:.3} and {:.3}",
        w.iter().map(|z| z.re).fold(f64::INFINITY, f64::min),
        worst(&|p| w[p].re)
    );
    println!(
        "largest |lap omega| {:.3}, largest |news| {:.3}",
        worst(&|p| lap[p].re.abs()),
        {
            let n = derivative(&grid, &c, &[-1, -1]);
            worst(&|p| (n[p] / w[p].re).abs())
        }
    );
    println!("R - r {:.1e}", worst(&|p| (b.r[p] - r).abs()));
    println!(
        "exp(2 beta) - omega {:.1e}",
        worst(&|p| ((2.0 * b.beta[p]).exp() - w[p].re).abs())
    );
    println!(
        "J {:.1e}, dJ/du {:.1e}",
        worst(&|p| b.j[p].abs()),
        worst(&|p| b.du_j[p].abs())
    );
    println!("U {:.1e}", worst(&|p| (b.u[p] - e[p] / r).abs()));
    println!(
        "W {:.1e}",
        worst(&|p| (b.w[p]
            - ((w[p].re + lap[p].re - 1.0) / r - 2.0 / (r * r * w[p].re * w[p].re)))
            .abs())
    );
}

/// The switches of `verification/cce-rounding-0.20/PLAN.md`.
fn switch(name: &str) -> StateUpdate {
    use StateFilter::*;
    let (j, x, compensated) = match name {
        "w0" => (Replace, Replace, false),
        "w1" => (Off, Replace, false),
        "w2" => (Replace, Off, false),
        "w3" => (Off, Off, false),
        "w4" => (Replace, Remove, false),
        "w5" => (Remove, Remove, false),
        "w6" => (Replace, Replace, true),
        "w7" => (Remove, Remove, true),
        _ => panic!("w0 to w7, not {name}"),
    };
    StateUpdate { j, x, compensated }
}

/// A field of size about 1 in the modes up to the filter, filtered again and again by either form: the largest change at a point.
fn round_trip(l_max: usize) {
    let grid = Grid::with_n_phi(l_max, 2 * l_max + 2);
    let l_filter = l_max - 2;
    println!("spin,times,replaced,removed");
    for spin in [0i64, 2] {
        let mut modes = vec![C64::ZERO; grid.n_modes()];
        let mut state = 1u64;
        for mode in &mut modes[(spin * spin) as usize..(l_filter + 1) * (l_filter + 1)] {
            let mut random = || {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                (state >> 11) as f64 / (1u64 << 53) as f64 - 0.5
            };
            *mode = C64::new(random(), random()) * (1.0 / l_max as f64);
        }
        let start = grid.inverse(spin, &modes);
        let (mut replaced, mut removed) = (start.clone(), start.clone());
        let change = |f: &[C64]| {
            f.iter()
                .zip(&start)
                .map(|(a, b)| (*a - *b).abs())
                .fold(0.0, f64::max)
        };
        for times in 1..=1000 {
            grid.filter(spin, &mut replaced, l_filter);
            let above = grid.part_above(spin, &removed, l_filter);
            removed.iter_mut().zip(&above).for_each(|(v, w)| *v -= *w);
            if [1, 125, 250, 500, 1000].contains(&times) {
                println!(
                    "{spin},{times},{:.3e},{:.3e}",
                    change(&replaced),
                    change(&removed)
                );
            }
        }
    }
}

/// Per step: the largest modes of news and strain (2 ≤ l ≤ l_max − 2) and the largest difference of a mode from the exact ones,
/// N = ð̄²ω/ω and h = ð̄² ∫ω du, at the points of the evolution's grid at the slice's own time.
fn robinson(a: f64, l_max: usize, dt: f64, t_end: f64, update: StateUpdate) {
    let src = source(a, t_end);
    let mut cce = Cce::new(CceParams::new(l_max, 12, dt, 0.0, t_end), &src).unwrap();
    cce.update = update;
    let start = src.scalar.at(&src.scalar.integral, -src.radius, l_max);
    println!("u,news,news_error,strain,strain_error");
    for s in cce.run().unwrap() {
        let grid = &cce.grid;
        let (c, mut i) = (
            src.scalar.at(&src.scalar.rows, s.u - src.radius, l_max),
            src.scalar.at(&src.scalar.integral, s.u - src.radius, l_max),
        );
        i.iter_mut().zip(&start).for_each(|(x, y)| *x -= *y);
        let w = derivative(grid, &c, &[]);
        let news: Vec<C64> = derivative(grid, &c, &[-1, -1])
            .iter()
            .zip(&w)
            .map(|(n, w)| *n / w.re)
            .collect();
        let strain = derivative(grid, &i, &[-1, -1]);
        let largest = |f: &[C64]| {
            let m = grid.forward(-2, f);
            (4..(l_max - 1) * (l_max - 1))
                .map(|q| m[q].abs())
                .fold(0.0f64, f64::max)
        };
        let minus =
            |a: &[C64], b: &[C64]| -> Vec<C64> { a.iter().zip(b).map(|(x, y)| *x - *y).collect() };
        println!(
            "{},{:.8e},{:.8e},{:.8e},{:.8e}",
            s.u,
            largest(&news),
            largest(&minus(&s.news, &news)),
            largest(&strain),
            largest(&minus(&s.strain, &strain))
        );
    }
}

/// The characteristic evolution of a run's recorded sphere at r = `radius`, with the record's modes up to `l_filter`. Every 10 and at the
/// end: the (2,2) mode of the strain on the slice and the inertial time minus the slice's own, at every point of the grid.
fn binary(file: &str, radius: f64, l_max: usize, l_filter: usize, t: [f64; 2], state_filter: StateFilter) {
    let run = RunOutput::read(Path::new(file)).unwrap();
    let name = pick_series(&run, None, Some(radius)).unwrap();
    let mut sphere = ModalWorldtube::from_series(run.series(&name).unwrap(), radius).unwrap();
    sphere.truncate(l_filter);
    let start = start_time(&sphere.times, Some(t[0])).unwrap();
    let parameters = CceParams {
        l_filter,
        state_filter,
        ..CceParams::new(l_max, 12, 0.2, start, t[1])
    };
    let mut cce = Cce::new(parameters, &sphere).unwrap();
    let points: Vec<String> = (0..cce.grid.size()).map(|p| format!("p{p}")).collect();
    println!("u,h22_re,h22_im,{}", points.join(","));
    let mut next = start;
    loop {
        let last = cce.time() >= t[1] - 1e-9;
        let s = if last { cce.sample() } else { cce.step() };
        let s = s.unwrap_or_else(|e| {
            println!("# ended early: {e}");
            std::process::exit(0)
        });
        if last || s.u >= next - 1e-9 {
            let h22 = cce.grid.forward(-2, &s.strain)[mode_index(2, 2)];
            let apart: Vec<String> = s.u_inertial.iter().map(|v| format!("{:e}", v - s.u)).collect();
            println!("{},{:e},{:e},{}", s.u, h22.re, h22.im, apart.join(","));
            next += 10.0;
        }
        if last {
            break;
        }
    }
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let number = |i: usize| a[i].parse::<f64>().unwrap();
    match (a.first().map(|s| s.as_str()), a.len()) {
        (Some("diagonal"), 6) => gauge_wave(true, &a[1..]),
        (Some("axis"), 6) => gauge_wave(false, &a[1..]),
        (Some("trumpet"), 3) => trumpet(&a[1], &a[2]),
        (Some("robinson"), 5 | 6) => {
            let update = switch(a.get(5).map_or("w0", |s| s.as_str()));
            robinson(number(1), number(2) as usize, number(3), number(4), update)
        }
        (Some("binary"), 8) => {
            let form = match a[7].as_str() {
                "replace" => StateFilter::Replace,
                "remove" => StateFilter::Remove,
                other => panic!("replace or remove, not {other}"),
            };
            binary(&a[1], number(2), number(3) as usize, number(4) as usize, [number(5), number(6)], form)
        }
        (Some("round-trip"), 2) => round_trip(number(1) as usize),
        (Some("robinson-start"), 3) => robinson_start(number(1), number(2) as usize),
        _ => panic!("see the head of solver/examples/new_checks_b.rs"),
    }
}
