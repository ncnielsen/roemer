//! The point kernel against known answers. The residual here is written with the generalized Kronecker deltas of East &
//! Ripley 2021, Eqs. (7)–(10), and shares only the curvature with the kernel.

use super::equations::*;
use super::linear::NU;

const ETA: [f64; 4] = [-1.0, 1.0, 1.0, 1.0];

/// Smooth fields with closed-form derivatives: plane waves on flat space. Fields 0..10 are g_ab, 10 is φ, 11..15 H_a.
struct Waves {
    k: Vec<[f64; 4]>,
    phase: Vec<f64>,
    amp: Vec<[f64; 15]>,
}

impl Waves {
    fn new(seed: u64, size: f64) -> Self {
        let mut s = seed;
        let mut rnd = || {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (s >> 33) as f64 / (1u64 << 31) as f64 * 2.0 - 1.0
        };
        let (mut k, mut phase, mut amp) = (vec![], vec![], vec![]);
        for _ in 0..5 {
            k.push([rnd(), rnd(), rnd(), rnd()]);
            phase.push(3.0 * rnd());
            amp.push(std::array::from_fn(|_| size * rnd()));
        }
        Self { k, phase, amp }
    }

    fn jet(&self, x: [f64; 4]) -> Jet {
        let mut j = Jet { g: [[0.0; 4]; 4], dg: [[[0.0; 4]; 4]; 4], ddg: [[[[0.0; 4]; 4]; 4]; 4], dphi: [0.0; 4], ddphi: [[0.0; 4]; 4], hh: [0.0; 4], dh: [[0.0; 4]; 4] };
        for a in 0..4 {
            j.g[a][a] = ETA[a];
        }
        for w in 0..self.k.len() {
            let k = &self.k[w];
            let arg = self.phase[w] + (0..4).map(|a| k[a] * x[a]).sum::<f64>();
            let (s, c) = arg.sin_cos();
            for (f, &(a, b)) in PAIRS.iter().enumerate() {
                for (a, b) in if a == b { vec![(a, b)] } else { vec![(a, b), (b, a)] } {
                    j.g[a][b] += self.amp[w][f] * s;
                    for m in 0..4 {
                        j.dg[m][a][b] += self.amp[w][f] * k[m] * c;
                        for n in 0..4 {
                            j.ddg[m][n][a][b] -= self.amp[w][f] * k[m] * k[n] * s;
                        }
                    }
                }
            }
            for m in 0..4 {
                j.dphi[m] += self.amp[w][10] * k[m] * c;
                j.hh[m] += self.amp[w][11 + m] * s;
                for n in 0..4 {
                    j.ddphi[m][n] -= self.amp[w][10] * k[m] * k[n] * s;
                    j.dh[n][m] += self.amp[w][11 + m] * k[n] * c;
                }
            }
        }
        j
    }
}

fn permutations() -> Vec<([usize; 4], f64)> {
    let mut v = vec![];
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                for d in 0..4 {
                    let p = [a, b, c, d];
                    let mut sign = 1.0;
                    let mut ok = true;
                    for i in 0..4 {
                        for j in i + 1..4 {
                            if p[i] == p[j] {
                                ok = false;
                            }
                            if p[i] > p[j] {
                                sign = -sign;
                            }
                        }
                    }
                    if ok {
                        v.push((p, sign));
                    }
                }
            }
        }
    }
    v
}

/// E^(g)_ab of Eq. (8) and E^(φ) of Eq. (7) with every second derivative in the jet, the deltas as δ^abcd_efgh = Σ sign.
fn covariant(j: &Jet, b1: f64, b2: f64) -> (M4, f64) {
    let cv = curvature(j);
    let gi = &cv.gi;
    // R^ij_ef
    let mut rm = [[[[0.0; 4]; 4]; 4]; 4];
    for i in 0..4 {
        for k in 0..4 {
            for e in 0..4 {
                for f in 0..4 {
                    for a in 0..4 {
                        for b in 0..4 {
                            rm[i][k][e][f] += gi[i][a] * gi[k][b] * cv.riem[a][b][e][f];
                        }
                    }
                }
            }
        }
    }
    let mut hess = [[0.0; 4]; 4];
    for a in 0..4 {
        for b in 0..4 {
            hess[a][b] = j.ddphi[a][b];
            for e in 0..4 {
                for f in 0..4 {
                    hess[a][b] -= gi[e][f] * cv.gam[f][a][b] * j.dphi[e];
                }
            }
        }
    }
    // ∇^g∇_c β
    let mut bm = [[0.0; 4]; 4];
    for g in 0..4 {
        for c in 0..4 {
            for e in 0..4 {
                bm[g][c] += gi[g][e] * (b1 * hess[e][c] + b2 * j.dphi[e] * j.dphi[c]);
            }
        }
    }
    let perms = permutations();
    let mut t = [[0.0; 4]; 4]; // δ^efcd_ijga R^ij_ef ∇^g∇_c β as [a][d]
    let mut gb = 0.0;
    for (up, s1) in &perms {
        for (dn, s2) in &perms {
            let s = s1 * s2; // δ^up_dn for two permutations of 0123
            let ([e, f, c, d], [i, k, g, a]) = (*up, *dn);
            t[a][d] += s * rm[i][k][e][f] * bm[g][c];
            gb += 0.25 * s * rm[i][k][e][f] * rm[g][a][c][d];
        }
    }
    let (mut box_phi, mut kin) = (0.0, 0.0);
    for a in 0..4 {
        for b in 0..4 {
            box_phi += gi[a][b] * hess[a][b];
            kin += gi[a][b] * j.dphi[a] * j.dphi[b];
        }
    }
    let mut e = [[0.0; 4]; 4];
    for a in 0..4 {
        for b in 0..4 {
            e[a][b] = cv.ric[a][b] - 0.5 * cv.r * j.g[a][b] - j.dphi[a] * j.dphi[b] + 0.5 * kin * j.g[a][b];
            for d in 0..4 {
                e[a][b] += t[a][d] * j.g[b][d] + t[b][d] * j.g[a][d]; // 2 δ^efcd_ijg(a g_b)d
            }
        }
    }
    (e, box_phi + b1 * gb)
}

/// The whole of Eqs. (7) and (10) with every second derivative in the jet. `dc` is ∇_d C^c.
fn residual(j: &Jet, b1: f64, b2: f64, p: &MghParams) -> [f64; NU] {
    let (e, ephi) = covariant(j, b1, b2);
    let (gi, n, nu) = inverse(&j.g);
    let aux = |g: &M4, amp: f64| -> M4 {
        let (gi, _, nu) = inverse(g);
        std::array::from_fn(|a| std::array::from_fn(|b| gi[a][b] - amp * nu[a] * nu[b]))
    };
    let hat = aux(&j.g, p.a_hat);
    // C^c on the jet's Taylor polynomial, its derivatives by 6th-order differences
    let c_up = |x: [f64; 4]| -> [f64; 4] {
        let mut g = j.g;
        let mut dg = j.dg;
        let mut hh = j.hh;
        for m in 0..4 {
            for a in 0..4 {
                hh[a] += j.dh[m][a] * x[m];
                for b in 0..4 {
                    g[a][b] += j.dg[m][a][b] * x[m];
                    for n in 0..4 {
                        g[a][b] += 0.5 * j.ddg[m][n][a][b] * x[m] * x[n];
                        dg[m][a][b] += j.ddg[m][n][a][b] * x[n];
                    }
                }
            }
        }
        let (gi, _, _) = inverse(&g);
        let tilde = aux(&g, p.a_tilde);
        std::array::from_fn(|c| {
            let mut s = 0.0;
            for e in 0..4 {
                s += gi[c][e] * hh[e];
                for a in 0..4 {
                    for b in 0..4 {
                        s += gi[c][e] * tilde[a][b] * 0.5 * (dg[a][e][b] + dg[b][e][a] - dg[e][a][b]);
                    }
                }
            }
            s
        })
    };
    let c0 = c_up([0.0; 4]);
    let gam = curvature(j).gam;
    let mut dc = [[0.0; 4]; 4];
    let h = 0.01;
    for d in 0..4 {
        let at = |s: f64| {
            let mut x = [0.0; 4];
            x[d] = s * h;
            c_up(x)
        };
        let v = [at(1.0), at(-1.0), at(2.0), at(-2.0), at(3.0), at(-3.0)];
        for c in 0..4 {
            dc[d][c] = (45.0 * (v[0][c] - v[1][c]) - 9.0 * (v[2][c] - v[3][c]) + (v[4][c] - v[5][c])) / (60.0 * h);
            for e in 0..4 {
                for f in 0..4 {
                    dc[d][c] += gi[c][f] * gam[f][d][e] * c0[e];
                }
            }
        }
    }
    let delta = |a: usize, b: usize| if a == b { 1.0 } else { 0.0 };
    // −P̂_d^cab ∇_c C^d, Eqs. (2)–(3)
    let mut u = [[0.0; 4]; 4];
    let nc: f64 = (0..4).map(|e| -n * delta(e, 0) * c0[e]).sum();
    for a in 0..4 {
        for b in 0..4 {
            for d in 0..4 {
                for c in 0..4 {
                    u[a][b] -= 0.5 * (delta(d, a) * hat[b][c] + delta(d, b) * hat[a][c] - delta(d, c) * hat[a][b]) * dc[c][d];
                }
            }
            u[a][b] -= 0.5 * p.kappa * (nu[a] * c0[b] + nu[b] * c0[a] + p.rho * nc * gi[a][b]);
        }
    }
    // lower, add E_ab and reverse the trace
    let mut low = e;
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                for d in 0..4 {
                    low[a][b] += j.g[a][c] * j.g[b][d] * u[c][d];
                }
            }
        }
    }
    let tr: f64 = (0..16).map(|k| gi[k / 4][k % 4] * low[k / 4][k % 4]).sum();
    let mut out = [0.0; NU];
    for (k, &(a, b)) in PAIRS.iter().enumerate() {
        out[k] = low[a][b] - 0.5 * tr * j.g[a][b];
    }
    out[10] = ephi;
    out
}

const P: MghParams = MghParams { a_tilde: 0.2, a_hat: 0.4, kappa: -0.7, rho: 0.0 };

/// S1: matrix and source equal the residual's, read off with the unknowns zero and one at a time, and the residual is
/// linear in them (a point with all of them at once).
#[test]
fn matrix_and_source_equal_the_residual() {
    for seed in 1..6 {
        let mut j = Waves::new(seed, 0.06).jet([0.3, -0.2, 0.5, 0.1]);
        let given = j.ddg[0][0];
        let given_phi = j.ddphi[0][0];
        let (b1, b2) = (0.3, -0.2);
        let s = system(&j, b1, b2, &P);
        j.ddg[0][0] = [[0.0; 4]; 4];
        j.ddphi[0][0] = 0.0;
        let zero = residual(&j, b1, b2, &P);
        let close = |x: f64, y: f64, what: String| assert!((x - y).abs() < 2e-10, "seed {seed} {what}: {x} against {y}");
        for k in 0..NU {
            close(s.source[k], zero[k], format!("source {k}"));
        }
        for col in 0..NU {
            let mut q = j;
            if col < 10 {
                let (a, b) = PAIRS[col];
                q.ddg[0][0][a][b] = 1.0;
                q.ddg[0][0][b][a] = 1.0;
            } else {
                q.ddphi[0][0] = 1.0;
            }
            let one = residual(&q, b1, b2, &P);
            for k in 0..NU {
                close(s.matrix[k][col], one[k] - zero[k], format!("matrix {k},{col}"));
            }
        }
        // all together: no products of the unknowns
        j.ddg[0][0] = given;
        j.ddphi[0][0] = given_phi + 1.0;
        let full = residual(&j, b1, b2, &P);
        for k in 0..NU {
            let mut x = s.source[k] + s.matrix[k][10] * (given_phi + 1.0);
            for (c, &(a, b)) in PAIRS.iter().enumerate() {
                x += s.matrix[k][c] * given[a][b];
            }
            close(x, full[k], format!("linearity {k}"));
        }
    }
}

/// The solution of the linear system makes the residual vanish.
#[test]
fn the_solution_satisfies_the_equations() {
    let mut j = Waves::new(9, 0.06).jet([0.1, 0.4, -0.3, 0.2]);
    let x = second_time_derivatives(&j, 0.1, 0.05, &P).unwrap();
    for (c, &(a, b)) in PAIRS.iter().enumerate() {
        j.ddg[0][0][a][b] = x[c];
        j.ddg[0][0][b][a] = x[c];
    }
    j.ddphi[0][0] = x[10];
    for r in residual(&j, 0.1, 0.05, &P) {
        assert!(r.abs() < 2e-10, "{r}");
    }
}

/// The Bianchi identity ∇^a E_ab + E_φ ∇_b φ = 0 for arbitrary fields: it fixes the factors and signs of the Gauss–Bonnet
/// terms in the metric equation against the one in the scalar equation, whatever the paper prints.
#[test]
fn the_divergence_of_the_metric_equation_is_the_scalar_equation() {
    let w = Waves::new(4, 0.05);
    let x0 = [0.2, 0.1, -0.4, 0.3];
    let (b1, b2) = (5.0, 0.0);
    let err = |h: f64| -> (f64, f64) {
        let j = w.jet(x0);
        let cv = curvature(&j);
        let (e, ephi) = covariant(&j, b1, b2);
        let gb = ephi - covariant(&j, 0.0, 0.0).1; // the Gauss–Bonnet part alone
        let (mut worst, mut size) = (0.0f64, 0.0f64);
        for b in 0..4 {
            let mut div = 0.0;
            for c in 0..4 {
                let at = |s: f64| {
                    let mut x = x0;
                    x[c] += s * h;
                    covariant(&w.jet(x), b1, b2).0
                };
                let v = [at(1.0), at(-1.0), at(2.0), at(-2.0)];
                for a in 0..4 {
                    let mut d = (8.0 * (v[0][a][b] - v[1][a][b]) - (v[2][a][b] - v[3][a][b])) / (12.0 * h);
                    for m in 0..4 {
                        for f in 0..4 {
                            d -= cv.gi[m][f] * (cv.gam[f][c][a] * e[m][b] + cv.gam[f][c][b] * e[a][m]);
                        }
                    }
                    div += cv.gi[a][c] * d;
                }
            }
            worst = worst.max((div + ephi * j.dphi[b]).abs());
            size = size.max((gb * j.dphi[b]).abs());
        }
        (worst, size)
    };
    let ((e1, size), (e2, _)) = (err(0.1), err(0.05));
    println!("identity: {e1:.3e} {e2:.3e}, Gauss–Bonnet part {size:.3e}, order {:.2}", (e1 / e2).log2());
    assert!((e1 / e2).log2() > 3.8 && e2 < 1e-3 * size, "{e1} {e2} {size}");
}

/// Kerr in Kerr–Schild coordinates, spin along z: g_ab = η_ab + 2H l_a l_b.
fn kerr_schild(m: f64, a: f64, x: [f64; 4]) -> (M4, f64) {
    let [_, x, y, z] = x;
    let r2 = x * x + y * y + z * z - a * a;
    let r = (0.5 * (r2 + (r2 * r2 + 4.0 * a * a * z * z).sqrt())).sqrt();
    let h = m * r * r * r / (r * r * r * r + a * a * z * z);
    let l = [1.0, (r * x + a * y) / (r * r + a * a), (r * y - a * x) / (r * r + a * a), z / r];
    (std::array::from_fn(|i| std::array::from_fn(|k| if i == k { ETA[i] } else { 0.0 } + 2.0 * h * l[i] * l[k])), r)
}

/// A jet from functions by fourth-order centred differences of step h, with H_a = −g̃^bc Γ_abc (so C_a = 0) and ∂_c H_a
/// differenced in the same way.
fn jet_of(metric: &dyn Fn([f64; 4]) -> M4, phi: &dyn Fn([f64; 4]) -> f64, a_tilde: f64, x: [f64; 4], h: f64) -> Jet {
    const D1: [(f64, f64); 4] = [(-2.0, 1.0 / 12.0), (-1.0, -8.0 / 12.0), (1.0, 8.0 / 12.0), (2.0, -1.0 / 12.0)];
    const D2: [(f64, f64); 5] = [(-2.0, -1.0 / 12.0), (-1.0, 16.0 / 12.0), (0.0, -30.0 / 12.0), (1.0, 16.0 / 12.0), (2.0, -1.0 / 12.0)];
    let at = |x: [f64; 4]| -> [f64; 17] {
        let g = metric(x);
        std::array::from_fn(|k| if k < 16 { g[k / 4][k % 4] } else { phi(x) })
    };
    let first = |x: [f64; 4], m: usize| -> [f64; 17] {
        let mut o = [0.0; 17];
        for (s, w) in D1 {
            let mut y = x;
            y[m] += s * h;
            let v = at(y);
            for k in 0..17 {
                o[k] += w * v[k] / h;
            }
        }
        o
    };
    let mat = |v: &[f64; 17]| -> M4 { std::array::from_fn(|a| std::array::from_fn(|b| v[4 * a + b])) };
    let source = |x: [f64; 4]| -> [f64; 4] {
        let g = metric(x);
        let (gi, _, nu) = inverse(&g);
        let dg: [M4; 4] = std::array::from_fn(|m| mat(&first(x, m)));
        std::array::from_fn(|c| {
            let mut s = 0.0;
            for a in 0..4 {
                for b in 0..4 {
                    s -= (gi[a][b] - a_tilde * nu[a] * nu[b]) * 0.5 * (dg[a][c][b] + dg[b][c][a] - dg[c][a][b]);
                }
            }
            s
        })
    };
    let mut j = Jet { g: metric(x), dg: [[[0.0; 4]; 4]; 4], ddg: [[[[0.0; 4]; 4]; 4]; 4], dphi: [0.0; 4], ddphi: [[0.0; 4]; 4], hh: source(x), dh: [[0.0; 4]; 4] };
    for m in 0..4 {
        let f = first(x, m);
        j.dg[m] = mat(&f);
        j.dphi[m] = f[16];
        for (s, w) in D1 {
            let mut y = x;
            y[m] += s * h;
            let v = source(y);
            for a in 0..4 {
                j.dh[m][a] += w * v[a] / h;
            }
        }
        for n in 0..4 {
            let mut o = [0.0; 17];
            let table: &[(f64, f64)] = if m == n { &D2 } else { &D1 };
            for &(s, w) in table {
                let mut y = x;
                y[n] += s * h;
                let v = if m == n { at(y) } else { first(y, m) };
                for k in 0..17 {
                    o[k] += w * v[k] / if m == n { h * h } else { h };
                }
            }
            j.ddg[m][n] = mat(&o);
            j.ddphi[m][n] = o[16];
        }
    }
    j
}

/// S3: 𝒢 on Schwarzschild (48 M²/r⁶) and Kerr, where the Ricci tensor vanishes and 𝒢 is the Kretschmann scalar
/// 48 M² (r² − s²)((r² + s²)² − 16 r² s²)/(r² + s²)⁶, s = a cos θ; fourth order in the differences.
#[test]
fn gauss_bonnet_scalar_of_black_holes() {
    for a in [0.0, 0.7] {
        let x = [0.0, 1.9, 0.8, 1.1];
        let (_, r) = kerr_schild(1.0, a, x);
        let s = a * x[3] / r;
        let q = r * r + s * s;
        let exact = 48.0 * (r * r - s * s) * (q * q - 16.0 * r * r * s * s) / q.powi(6);
        let err = |h: f64| {
            let j = jet_of(&|y| kerr_schild(1.0, a, y).0, &|_| 0.0, 0.2, x, h);
            (curvature(&j).gauss_bonnet().0 / exact - 1.0).abs()
        };
        let (e1, e2) = (err(0.08), err(0.04));
        println!("a = {a}: G = {exact:.6}, errors {e1:.3e} {e2:.3e}, order {:.2}", (e1 / e2).log2());
        assert!((3.7..4.4).contains(&(e1 / e2).log2()) && e2 < 1e-3, "{e1} {e2}");
    }
}

/// The decoupling limit on Schwarzschild, φ = (2λ/Mr)(1 + M/r + 4M²/3r²): static in the scalar equation, and the metric's
/// second time derivatives are of order λ². Both the scalar's sign and the black hole itself (λ → 0) are tested.
#[test]
fn static_scalar_in_the_decoupling_limit() {
    let x = [0.0, 1.9, 0.8, 1.1];
    let rates = |lambda: f64, h: f64| {
        let phi = |y: [f64; 4]| {
            let r = (y[1] * y[1] + y[2] * y[2] + y[3] * y[3]).sqrt();
            2.0 * lambda / r * (1.0 + 1.0 / r + 4.0 / (3.0 * r * r))
        };
        let j = jet_of(&|y| kerr_schild(1.0, 0.0, y).0, &phi, P.a_tilde, x, h);
        let u = second_time_derivatives(&j, lambda, 0.0, &MghParams { kappa: -1.0, ..P }).unwrap();
        (u[..10].iter().fold(0.0f64, |m, v| m.max(v.abs())), (u[10] / lambda).abs())
    };
    // the scalar: fourth order to zero at a λ whose square is below the differences
    let (e1, e2) = (rates(1e-5, 0.08).1, rates(1e-5, 0.04).1);
    println!("scalar: {e1:.3e} {e2:.3e}, order {:.2}", (e1 / e2).log2());
    assert!((3.7..4.4).contains(&(e1 / e2).log2()), "{e1} {e2}");
    // the metric: the back-reaction falls as λ²
    let (g1, g2) = (rates(0.04, 0.01).0, rates(0.02, 0.01).0);
    println!("metric: {g1:.3e} {g2:.3e}, power {:.2}", (g1 / g2).log2());
    assert!(((g1 / g2).log2() - 2.0).abs() < 0.2, "{g1} {g2}");
}
