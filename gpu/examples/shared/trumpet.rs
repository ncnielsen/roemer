//! The stationary 1+log slice (n = 2) of a hole without spin, in isotropic coordinates: Hannam et al. 2008, arXiv:0804.0628, Eqs. 34, 39, 43 and
//! 51 to 58, written from the equations. R is the areal radius, r the isotropic one, and the mass is 1 until [`Trumpet::adm`].
//!
//! The slice: α² = 1 − 2/R + b² with b = C e^{α/2}/R², C² = (3 + √10)³ e^{3 − √10}/128. b is the shift along the unit normal of the sphere (the
//! paper's β), so β^R = αb. In Roemer's convention, ∂_t γ_ij = −2αK_ij + L_β γ_ij, the slice at rest has K_ij = L_β γ_ij/(2α): K^R_R = db/dR,
//! K^θ_θ = b/R, K = db/dR + 2b/R > 0. From ∂_t α = β^i ∂_i α − 2αK = 0 also K = ½ b dα/dR.
//!
//! The isotropic radius: d ln r/d ln R = 1/α and r/R → 1 far away, so ln(r/R) = −∫_R^∞ (1/α − 1) dR/R, which is r = R − 1 + O(1/R), as for
//! Schwarzschild's isotropic coordinates. γ_ij = (R/r)² δ_ij, β^i = x^i b/R.
//!
//! Where α = √10 − 3 the implicit equation has two solutions that cross (a double root). There the common factor is divided out by hand
//! ([`near_crossing`]), so nothing is lost to rounding.

/// The lapse where the two solutions cross, and the areal radius there: 1/(4α).
fn crossing() -> (f64, f64) {
    let a = 10f64.sqrt() - 3.0;
    (a, 0.25 / a)
}

/// C².
pub fn c_squared() -> f64 {
    let s = 10f64.sqrt();
    (3.0 + s).powi(3) * (3.0 - s).exp() / 128.0
}

/// b(α, R), the shift along the unit normal.
pub fn normal_shift(alpha: f64, areal: f64) -> f64 {
    c_squared().sqrt() * (0.5 * alpha).exp() / (areal * areal)
}

/// (e^u − 1)/u and (e^u − 1 − u)/u².
fn exponentials(u: f64) -> (f64, f64) {
    let (mut e2, mut term) = (0.0, 0.5);
    for k in 3..30 {
        e2 += term;
        term *= u / k as f64;
    }
    (1.0 + u * e2, e2)
}

/// (R, dR/dα) for α from 0 to about 0.5. With α = α_c + u and R = R_c (1 + u m), the equation divided by u² is
/// 1 + 8α_c m²/(1 + um) − 2α_c [E₂/(1 + um)⁴ − 4m + (1 + u) m² Q] = 0, Q = (10 + 20w + 15w² + 4w³)/(1 + w)⁴, w = um; its roots m are
/// far apart. The larger one is the slice (R grows with α).
pub fn near_crossing(alpha: f64) -> (f64, f64) {
    let (ac, rc) = crossing();
    let u = alpha - ac;
    let (e1, e2) = exponentials(u);
    let g = |m: f64| {
        let w = u * m;
        let s = 1.0 + w;
        let q = (10.0 + w * (20.0 + w * (15.0 + 4.0 * w))) / s.powi(4);
        1.0 + 8.0 * ac * m * m / s - 2.0 * ac * (e2 / s.powi(4) - 4.0 * m + (1.0 + u) * m * m * q)
    };
    // between the two roots g is positive at m = 0 and it is negative beyond the larger one
    let (mut lo, mut hi) = (0.2, 3.0);
    assert!(g(lo) > 0.0 && g(hi) < 0.0, "lapse {alpha}: the root is not between {lo} and {hi}");
    while hi - lo > 1e-9 {
        let m = 0.5 * (lo + hi);
        if g(m) > 0.0 { lo = m } else { hi = m }
    }
    let (gl, gh) = (g(lo), g(hi));
    let m = lo + (hi - lo) * gl / (gl - gh);
    // dw/dα = −(F_α/u)/(F_w/u)
    let w = u * m;
    let s = 1.0 + w;
    let p = -(4.0 + w * (6.0 + w * (4.0 + w))) / s.powi(4);
    let f_alpha = 2.0 - 2.0 * ac * (e1 / s.powi(4) + m * p);
    let f_w = 8.0 * ac / s.powi(5) * (e1 - m * (3.0 + w * (3.0 + w)));
    (rc * s, -rc * f_alpha / f_w)
}

/// (α, dα/dR) at an areal radius of 1.8 or more, away from the crossing.
pub fn far(areal: f64) -> (f64, f64) {
    let (c2, s) = (c_squared(), 1.0 / areal);
    let mut a = 1.0;
    // Newton from above on a convex function: it comes down to the larger root
    for _ in 0..60 {
        let e = c2 * f64::exp(a) * s.powi(4);
        let step = (a * a - 1.0 + 2.0 * s - e) / (2.0 * a - e);
        a -= step;
        if step.abs() < 1e-16 {
            break;
        }
    }
    let b2 = c2 * a.exp() * s.powi(4);
    (a, 2.0 * s * (s - 2.0 * b2) / (2.0 * a - b2))
}

/// ln(r/R) = −∫₀^{1/R} (1/α − 1)/s ds, with (1/α − 1)/s = (2 − C² e^α s³)/(α(1 + α)): smooth down to s = 0. Gauss–Legendre, five points on 64
/// equal parts. For R ≥ 1.8.
pub fn ln_ratio(areal: f64) -> f64 {
    let (a, b) = ((5.0 - 2.0 * (10.0f64 / 7.0).sqrt()).sqrt() / 3.0, (5.0 + 2.0 * (10.0f64 / 7.0).sqrt()).sqrt() / 3.0);
    let (wa, wb) = ((322.0 + 13.0 * 70f64.sqrt()) / 900.0, (322.0 - 13.0 * 70f64.sqrt()) / 900.0);
    let nodes = [(0.0, 128.0 / 225.0), (a, wa), (-a, wa), (b, wb), (-b, wb)];
    let half = 0.5 / areal / 64.0;
    let c2 = c_squared();
    let mut sum = 0.0;
    for k in 0..64 {
        for (x, w) in nodes {
            let s = half * (2 * k + 1) as f64 + half * x;
            let lapse = far(1.0 / s).0;
            sum += w * half * (2.0 - c2 * lapse.exp() * s.powi(3)) / (lapse * (1.0 + lapse));
        }
    }
    -sum
}

/// The areal radius of the throat (α = 0).
pub fn throat() -> f64 {
    near_crossing(0.0).0
}

/// The isotropic radius of the horizon (R = 2).
pub fn horizon_radius() -> f64 {
    2.0 * ln_ratio(2.0).exp()
}

/// The slice at one isotropic radius: α, R, dα/dR.
#[derive(Clone, Copy, Debug)]
pub struct Point {
    pub alpha: f64,
    pub areal: f64,
    pub slope: f64,
}

impl Point {
    /// b, the shift along the unit normal.
    pub fn b(&self) -> f64 {
        normal_shift(self.alpha, self.areal)
    }
    /// The trace of K.
    pub fn k(&self) -> f64 {
        0.5 * self.b() * self.slope
    }
    /// db/dR = K^R_R.
    pub fn b_slope(&self) -> f64 {
        self.b() * (0.5 * self.slope - 2.0 / self.areal)
    }
}

/// Steps of the table in ln r.
const STEP: f64 = 1.0 / 256.0;
/// The table holds the isotropic radii from 10⁻⁴ to 10⁴.
pub const SMALLEST: f64 = 1e-4;
const LARGEST: f64 = 1e4;

/// γ_ij, K_ij, α and β^i at a point.
pub type Adm = ([f64; 6], [f64; 6], f64, [f64; 3]);

/// (α, R, dα/dR) at equal steps of ln r; between them a polynomial through six points. The step is far below every spacing of a grid and the
/// error of the polynomial below the rounding error, so differences on a grid see a smooth function.
pub struct Trumpet {
    start: f64,
    table: Vec<[f64; 3]>,
}

impl Trumpet {
    pub fn new() -> Self {
        let horizon = horizon_radius().ln();
        let inner = ((horizon - SMALLEST.ln()) / STEP).ceil() as usize + 3;
        let outer = ((LARGEST.ln() - horizon) / STEP).ceil() as usize + 3;
        const PARTS: usize = 8;
        let h = STEP / PARTS as f64;
        // the fourth-order Runge–Kutta step of y' = f(y)
        let rk4 = |y: f64, h: f64, f: &dyn Fn(f64) -> f64| {
            let k1 = f(y);
            let k2 = f(y + 0.5 * h * k1);
            let k3 = f(y + 0.5 * h * k2);
            let k4 = f(y + h * k3);
            y + h / 6.0 * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        };
        // inwards: dα/d ln r = αR/(dR/dα)
        let inwards = |a: f64| {
            let (areal, d) = near_crossing(a);
            a * areal / d
        };
        let mut a = far(2.0).0;
        let mut table = Vec::with_capacity(inner + outer + 1);
        for _ in 0..inner {
            for _ in 0..PARTS {
                a = rk4(a, -h, &inwards);
            }
            let (areal, d) = near_crossing(a);
            table.push([a, areal, 1.0 / d]);
        }
        table.reverse();
        // outwards: dR/d ln r = αR
        let outwards = |areal: f64| far(areal).0 * areal;
        let mut areal = 2.0;
        for k in 0..=outer {
            if k > 0 {
                for _ in 0..PARTS {
                    areal = rk4(areal, h, &outwards);
                }
            }
            let (a, d) = far(areal);
            table.push([a, areal, d]);
        }
        Self { start: horizon - inner as f64 * STEP, table }
    }

    /// The slice at the isotropic radius `r` (mass 1); `None` outside the table.
    pub fn at(&self, r: f64) -> Option<Point> {
        if !(SMALLEST..=LARGEST).contains(&r) {
            return None;
        }
        let s = (r.ln() - self.start) / STEP;
        let first = s.floor() as usize - 2;
        let x = s - first as f64;
        let mut v = [0.0; 3];
        for i in 0..6 {
            let w: f64 = (0..6).filter(|&j| j != i).map(|j| (x - j as f64) / (i as f64 - j as f64)).product();
            v.iter_mut().zip(self.table[first + i]).for_each(|(v, t)| *v += w * t);
        }
        Some(Point { alpha: v[0], areal: v[1], slope: v[2] })
    }

    /// (γ_ij, K_ij, α, β^i) at `x` from the hole of mass `mass`; `None` where the table has no value (at the hole itself).
    pub fn adm(&self, mass: f64, x: [f64; 3]) -> Option<Adm> {
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        let p = self.at(r / mass)?;
        let psi4 = (p.areal * mass / r).powi(2);
        let (radial, across) = (p.b_slope() / mass, p.b() / (p.areal * mass));
        let n = x.map(|v| v / r);
        let pairs = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];
        let delta = |i: usize, j: usize| if i == j { 1.0 } else { 0.0 };
        let gamma = pairs.map(|(i, j)| psi4 * delta(i, j));
        let k = pairs.map(|(i, j)| psi4 * (across * delta(i, j) + (radial - across) * n[i] * n[j]));
        Some((gamma, k, p.alpha, x.map(|v| v * across)))
    }
}
