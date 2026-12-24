//! Problems with known answers for convergence tests: their exact solutions, shared by the
//! processor's tests and the GPU's, so that both measure the same thing.
//!
//! - [`EntropyWave`]: a density wave carried by a uniform flow at uniform pressure, an exact solution of the
//!   relativistic Euler equations in flat space for any profile (here a sine along an oblique direction).
//! - [`Michel`]: spherical (Michel 1972) accretion of a polytropic gas onto a Schwarzschild black hole, stationary,
//!   in Kerr–Schild coordinates: the standard test of the curved-spacetime fluxes and sources.
//! - [`AlfvenWave`]: the large-amplitude circularly polarised Alfvén wave of Del Zanna, Zanotti, Bucciantini &
//!   Londrillo 2007 (A&A 473, 11, sec. 4.1), an exact solution of relativistic MHD for any amplitude, along an
//!   oblique direction.

/// The ADM quantities at a point (γ_ij, K_ij in the order xx, xy, xz, yy, yz, zz; α; β^i), as
/// [`crate::spacetime::z4c_grid::Z4cGrid::fill_from_adm`] takes them.
pub type Adm = ([f64; 6], [f64; 6], f64, [f64; 3]);

/// Flat space in Cartesian coordinates.
pub const FLAT: Adm = ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]);

/// ρ = ρ₀ (1 + A sin(k·(x − v t))), velocity `v`, pressure `p`: an exact solution of the relativistic Euler
/// equations in flat space (a contact wave: only the density varies, and it is carried with the flow).
#[derive(Clone, Copy, Debug)]
pub struct EntropyWave {
    pub rho0: f64,
    pub amp: f64,
    pub k: [f64; 3],
    pub v: [f64; 3],
    pub p: f64,
}

impl EntropyWave {
    /// The wave of the fluid convergence tests: ρ = 1 + 0.2 sin(π(x + y − 0.5 t)) (k = (π, π, 0)), v = (0.3, 0.2,
    /// 0.1), p = 1: oblique to the grid, moving along all three axes.
    pub const OBLIQUE: Self = Self { rho0: 1.0, amp: 0.2, k: [std::f64::consts::PI, std::f64::consts::PI, 0.0], v: [0.3, 0.2, 0.1], p: 1.0 };

    /// The primitives (ρ, v^x, v^y, v^z, p) at `x` and time `t`.
    pub fn prim(&self, x: [f64; 3], t: f64) -> [f64; 5] {
        let ph: f64 = (0..3).map(|a| self.k[a] * (x[a] - self.v[a] * t)).sum();
        [self.rho0 * (1.0 + self.amp * ph.sin()), self.v[0], self.v[1], self.v[2], self.p]
    }

    /// The same with ρ replaced by its mean over the cube of side `h` centred at `x`: the sine's amplitude times
    /// Π_a sinc(k_a h/2).
    pub fn cell_mean(&self, x: [f64; 3], t: f64, h: f64) -> [f64; 5] {
        let sinc = |z: f64| if z == 0.0 { 1.0 } else { z.sin() / z };
        let fac: f64 = (0..3).map(|a| sinc(0.5 * self.k[a] * h)).product();
        let ph: f64 = (0..3).map(|a| self.k[a] * (x[a] - self.v[a] * t)).sum();
        [self.rho0 * (1.0 + self.amp * fac * ph.sin()), self.v[0], self.v[1], self.v[2], self.p]
    }
}

/// The half-width of the oblique wave's box (the grid spans [−1, 1]³).
pub const WAVE_HALF: f64 = 1.0;

/// The duration of the oblique-wave runs: long enough for the error to be the scheme's, short enough that nothing
/// from the outer boundary (held at the initial state: contacts enter at |v| ≤ 0.37, sound at under 0.9) reaches
/// the measured region |x|, |y|, |z| ≤ [`WAVE_REGION`]: t = 0.1 for MC, 0.05 for the costlier fifth-order runs.
pub fn wave_time(rec: crate::hydro::fluid_scheme::Reconstruction) -> f64 {
    if rec == crate::hydro::fluid_scheme::Reconstruction::Mc { 0.1 } else { 0.05 }
}

/// The measured region of the oblique wave: the cube |x|, |y|, |z| ≤ 0.5.
pub const WAVE_REGION: f64 = 0.5;

/// The steps of an oblique-wave run on spacing `h` to `t_end`: Δt = 0.25 h for MC; for the fifth-order
/// reconstructions Δt ∝ h^{5/3} (0.25 h at h = 1/8) so that RK3's error falls as h⁵. Returns (steps, Δt).
pub fn wave_steps(h: f64, rec: crate::hydro::fluid_scheme::Reconstruction, t_end: f64) -> (usize, f64) {
    let cfl = if rec == crate::hydro::fluid_scheme::Reconstruction::Mc { 0.25 } else { 0.25 * (h / 0.125).powf(2.0 / 3.0) };
    let steps = (t_end / (cfl * h)).ceil() as usize;
    (steps, t_end / steps as f64)
}

/// The oblique wave ([`EntropyWave::OBLIQUE`], Γ = 5/3) on the single-grid fluid ([`crate::hydro::fluid3d::Fluid3d`]) of `n`
/// points per side on [−1, 1]³, flat space, the reconstruction `rec` with HLLE: the grid and the fluid.
pub fn wave_fluid3d(n: usize, rec: crate::hydro::fluid_scheme::Reconstruction) -> (crate::spacetime::z4c_grid::Z4cGrid, crate::hydro::fluid3d::Fluid3d) {
    use crate::hydro::fluid_options::FluidOptions;
    let h = 2.0 * WAVE_HALF / (n - 1) as f64;
    let mut g = crate::spacetime::z4c_grid::Z4cGrid::new(n, h, crate::spacetime::z4c_grid::Z4cBoundary::Sommerfeld);
    g.fill_from_adm(|_| FLAT);
    let f = crate::hydro::fluid3d::Fluid3d::new(&g, FluidOptions::new(crate::hydro::eos::GammaLaw { gamma: 5.0 / 3.0 }, 1e-10).with_reconstruction(rec), |x| EntropyWave::OBLIQUE.prim(x, 0.0));
    (g, f)
}

/// The mean |ρ − ρ_exact| at time `t` over the points of `grid` in the measured region, `q` the primitives at the
/// points (a [`crate::hydro::fluid3d::Fluid3d`]'s, or downloaded from the GPU).
pub fn wave_error_points(grid: &crate::spacetime::z4c_grid::Z4cGrid, q: &[[f64; 5]], t: f64) -> f64 {
    let n = grid.n();
    let (mut s, mut c) = (0.0, 0usize);
    for ix in 0..n {
        for iy in 0..n {
            for iz in 0..n {
                let x = grid.point(ix, iy, iz);
                if x.iter().all(|v| v.abs() <= WAVE_REGION + 1e-12) {
                    s += (q[(ix * n + iy) * n + iz][0] - EntropyWave::OBLIQUE.prim(x, t)[0]).abs();
                    c += 1;
                }
            }
        }
    }
    s / c as f64
}

/// The oblique wave on the refinement-tree fluid ([`crate::hydro::fluid_tree::FluidTree`], cell-centred, Cowling): level 0
/// of `n0` points per side on [−1, 1]³, and if `refined` a box of half its spacing and half-width 0.375 centred at
/// (0.125, 0.125, 0), so that its faces cross the measured region and the wave runs through them; the prolongation
/// `how`. Every cell starts with the wave's mean over the cell ([`EntropyWave::cell_mean`]), not its value at the
/// centre: the tree's cells hold cell averages, for which the restriction (the mean of eight children) and the
/// prolongation are built; with centre values the restriction is itself an O(h²) step (the mean of eight centre
/// values differs from the coarse centre value by h_fine²/8 ∇²ρ), which then sets the interface's order whatever the
/// prolongation (measured 19 Dec 2026: with exact ghost values on the fine side, the coarse cells next to the covered
/// region still converged at about 0.9 pointwise).
pub fn wave_tree(n0: usize, rec: crate::hydro::fluid_scheme::Reconstruction, refined: bool, how: crate::hydro::fluid_cells::Prolongation) -> crate::hydro::fluid_tree::FluidTree {
    use crate::hydro::fluid_options::FluidOptions;
    use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
    let h0 = 2.0 * WAVE_HALF / (n0 - 1) as f64;
    let mut boxes = vec![vec![(Z4cGrid::new(n0, h0, Z4cBoundary::Sommerfeld), [0.0; 3])]];
    if refined {
        let n1 = (0.75 / (0.5 * h0)).round() as usize + 1;
        boxes.push(vec![(Z4cGrid::new(n1, 0.5 * h0, Z4cBoundary::Sommerfeld), [0.125, 0.125, 0.0])]);
    }
    let mut t = crate::mesh::refinement_tree::RefinedTree::new(boxes).expect("a valid tree");
    t.fill_from_adm(|_| FLAT);
    let opts = FluidOptions::new(crate::hydro::eos::GammaLaw { gamma: 5.0 / 3.0 }, 1e-10).with_reconstruction(rec).with_prolongation(how);
    let mut f = crate::hydro::fluid_tree::FluidTree::new(t, opts, |x| EntropyWave::OBLIQUE.prim(x, 0.0), crate::spacetime::z4c::Z4cParams::default(), 0.1, true).expect("the fluid");
    // the cell means (flat space: the conserved variables are linear in ρ at fixed v and p, so the mean of the
    // conserved variables is that of ρ's means); every box, so that the covered cells hold their children's mean
    for fl in f.fluids.iter_mut().flatten() {
        for q in 0..fl.u.len() {
            let pr = EntropyWave::OBLIQUE.cell_mean(fl.centre_of(q), 0.0, fl.h);
            fl.u[q] = flat_cons(pr, 5.0 / 3.0);
            fl.q[q] = pr;
        }
    }
    f
}

/// The conserved variables (D, S_i, τ) of the primitives `q` of a Γ-law gas in flat space.
fn flat_cons(q: [f64; 5], gamma: f64) -> [f64; 5] {
    let w2 = 1.0 / (1.0 - (q[1] * q[1] + q[2] * q[2] + q[3] * q[3]));
    let rhw2 = (q[0] + gamma / (gamma - 1.0) * q[4]) * w2;
    let d = q[0] * w2.sqrt();
    [d, rhw2 * q[1], rhw2 * q[2], rhw2 * q[3], rhw2 - q[4] - d]
}

/// The mean |ρ − ρ̄_exact| at time `t` over the composite grid's cells in the measured region (volume-weighted),
/// ρ̄_exact the exact solution's mean over each cell ([`EntropyWave::cell_mean`]).
pub fn wave_error_tree(f: &crate::hydro::fluid_tree::FluidTree, t: f64) -> f64 {
    let inside = |x: [f64; 3]| x.iter().all(|v| v.abs() <= WAVE_REGION);
    let num = f.composite_sum(|fl, q, vol| {
        let x = fl.centre_of(q);
        if inside(x) { (fl.q[q][0] - EntropyWave::OBLIQUE.cell_mean(x, t, fl.h)[0]).abs() * vol } else { 0.0 }
    });
    let den = f.composite_sum(|fl, q, vol| if inside(fl.centre_of(q)) { vol } else { 0.0 });
    num / den
}

/// Schwarzschild of mass `m` in Kerr–Schild coordinates centred at the origin: γ_ij = δ_ij + 2H l_i l_j, α = (1 +
/// 2H)^{−1/2}, β^i = 2H/(1 + 2H) l^i, K_ij = (2H α / r)(δ_ij − (2 + H) l_i l_j), with H = m/r and l = x/r (Cook 2000,
/// Living Rev. Relativ. 3, 5, eq. 52–54 with a = 0).
pub fn kerr_schild_schwarzschild(m: f64) -> impl Fn([f64; 3]) -> Adm + Sync + Copy {
    move |x: [f64; 3]| {
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt().max(1e-12);
        let hh = m / r;
        let l = [x[0] / r, x[1] / r, x[2] / r];
        let alpha = 1.0 / (1.0 + 2.0 * hh).sqrt();
        const PAIRS: [(usize, usize); 6] = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];
        let d = |i: usize, j: usize| if i == j { 1.0 } else { 0.0 };
        let g = PAIRS.map(|(i, j)| d(i, j) + 2.0 * hh * l[i] * l[j]);
        let k = PAIRS.map(|(i, j)| 2.0 * hh * alpha / r * (d(i, j) - (2.0 + hh) * l[i] * l[j]));
        let b = 2.0 * hh / (1.0 + 2.0 * hh);
        (g, k, alpha, [b * l[0], b * l[1], b * l[2]])
    }
}

/// Michel accretion of a polytrope p = K ρ^Γ onto a Schwarzschild black hole of mass `m`: the transonic solution
/// through the sonic radius `r_c` with ρ(r_c) = `rho_c` (Michel 1972, Astrophys. Space Sci. 15, 153; in the form of
/// Hawley, Smarr & Wilson 1984, ApJ 277, 296, sec. IV: ρ u r² = const, h²(1 − 2m/r + u²) = const, u = −u^r, with
/// u_c² = m/(2 r_c) and c_s² = u_c²/(1 − 3u_c²) at the sonic point). K follows from the sound speed there.
#[derive(Clone, Copy, Debug)]
pub struct Michel {
    pub m: f64,
    pub gamma: f64,
    pub k: f64,
    pub r_c: f64,
    /// ρ u r² (the accretion rate over 4π).
    c1: f64,
    /// h²(1 − 2m/r + u²).
    c2: f64,
}

impl Michel {
    pub fn new(m: f64, gamma: f64, r_c: f64, rho_c: f64) -> Self {
        let uc2 = m / (2.0 * r_c);
        let a2 = uc2 / (1.0 - 3.0 * uc2);
        // θ = K ρ^{Γ−1}: h = 1 + Γ/(Γ − 1) θ and c_s² = Γ θ/h
        let theta = a2 / (gamma - a2 * gamma / (gamma - 1.0));
        let k = theta / rho_c.powf(gamma - 1.0);
        let hc = 1.0 + gamma / (gamma - 1.0) * theta;
        Self { m, gamma, k, r_c, c1: rho_c * uc2.sqrt() * r_c * r_c, c2: hc * hc * (1.0 - 3.0 * uc2) }
    }

    fn enthalpy(&self, rho: f64) -> f64 {
        1.0 + self.gamma / (self.gamma - 1.0) * self.k * rho.powf(self.gamma - 1.0)
    }

    /// The Bernoulli residual at radius r for inflow speed u.
    fn bernoulli(&self, r: f64, u: f64) -> f64 {
        let rho = self.c1 / (u * r * r);
        let h = self.enthalpy(rho);
        h * h * (1.0 - 2.0 * self.m / r + u * u) - self.c2
    }

    /// The inflow speed u = −u^r at radius r: subsonic outside r_c, supersonic inside (the root on the side of the
    /// Bernoulli function's minimum in ln u, found by golden section, then bisection to round-off).
    pub fn u(&self, r: f64) -> f64 {
        let f = |s: f64| self.bernoulli(r, s.exp());
        // the minimum of f over ln u in [ln 1e-8, ln 10]
        let (mut a, mut b) = ((1e-8f64).ln(), (10.0f64).ln());
        let g = 0.5 * (5f64.sqrt() - 1.0);
        for _ in 0..200 {
            let (c, d) = (b - g * (b - a), a + g * (b - a));
            if f(c) < f(d) { b = d } else { a = c }
        }
        let smin = 0.5 * (a + b);
        let (mut lo, mut hi) = if r >= self.r_c { ((1e-8f64).ln(), smin) } else { (smin, (10.0f64).ln()) };
        let flo = f(lo);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if (f(mid) > 0.0) == (flo > 0.0) { lo = mid } else { hi = mid }
        }
        (0.5 * (lo + hi)).exp()
    }

    /// The rest-mass density at radius r.
    pub fn rho(&self, r: f64) -> f64 {
        let u = self.u(r);
        self.c1 / (u * r * r)
    }

    /// The primitives (ρ, Valencia v^i, p) at `x` in Kerr–Schild coordinates: u^r = −u, u_t = −E with E² = 1 − 2H
    /// + u² (H = m/r; u_t is the same in Schwarzschild and Kerr–Schild time), so u^t = (E − 2Hu)/(1 − 2H) = (1 + (1 +
    /// 2H) u²)/(E + 2Hu) (the second form regular at the horizon); W = α u^t, v^i = u^i/W + β^i/α.
    pub fn prim(&self, x: [f64; 3]) -> [f64; 5] {
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        let u = self.u(r);
        let rho = self.c1 / (u * r * r);
        let hh = self.m / r;
        let e = (1.0 - 2.0 * hh + u * u).sqrt();
        let ut = (1.0 + (1.0 + 2.0 * hh) * u * u) / (e + 2.0 * hh * u);
        let alpha = 1.0 / (1.0 + 2.0 * hh).sqrt();
        let br = 2.0 * hh / (1.0 + 2.0 * hh);
        let vr = -u / (alpha * ut) + br / alpha;
        [rho, vr * x[0] / r, vr * x[1] / r, vr * x[2] / r, self.k * rho.powf(self.gamma)]
    }
}

/// The Michel flow of the convergence tests: M = 1, Γ = 4/3, sonic radius 8 M, ρ = 1 there.
pub fn michel() -> Michel {
    Michel::new(1.0, 4.0 / 3.0, 8.0, 1.0)
}

/// The radius inside which the Michel tests hold the fluid at the atmosphere (hydro-excision, inside the horizon at
/// 2 M, where every characteristic points inward).
pub const MICHEL_EXCISION: f64 = 1.5;

/// The measured shell of the Michel tests, 2.2 M ≤ r ≤ 3.6 M: outside the horizon, where the flow is fastest and
/// the curvature largest.
pub const MICHEL_SHELL: (f64, f64) = (2.2, 3.6);

/// Kerr–Schild Schwarzschild (M = 1) with the radius clamped to 0.5 M below that (deep inside the excised region, so
/// that no grid point sits on the singularity; the cells the fluid evolves see only the exact metric).
pub fn michel_adm(x: [f64; 3]) -> Adm {
    let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
    if r < 1e-9 {
        return kerr_schild_schwarzschild(1.0)([0.0, 0.5, 0.0]);
    }
    let s = if r < 0.5 { 0.5 / r } else { 1.0 };
    kerr_schild_schwarzschild(1.0)([x[0] * s, x[1] * s, x[2] * s])
}

/// The Michel flow ([`michel`]) on one box of the refinement-tree fluid, half-width `half`, spacing `h`, centred on
/// the hole; the spacetime fixed ([`michel_adm`]), the fluid the exact solution at the cells' centres outside
/// [`MICHEL_EXCISION`] and held at the atmosphere inside it (`set_excision`), the reconstruction `rec` with HLLE,
/// Γ-law 4/3 (the flow is isentropic). The outer ghost cells stay at the exact solution, which is stationary.
pub fn michel_tree(h: f64, half: f64, rec: crate::hydro::fluid_scheme::Reconstruction) -> crate::hydro::fluid_tree::FluidTree {
    use crate::hydro::fluid_options::FluidOptions;
    use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
    let mi = michel();
    let n = (2.0 * half / h).round() as usize + 1;
    let mut t = crate::mesh::refinement_tree::RefinedTree::new(vec![vec![(Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld), [0.0; 3])]]).expect("a valid tree");
    t.fill_from_adm(michel_adm);
    let prim = move |x: [f64; 3]| {
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        if r < MICHEL_EXCISION { [1e-10, 0.0, 0.0, 0.0, 1e-14] } else { mi.prim(x) }
    };
    let mut f = crate::hydro::fluid_tree::FluidTree::new(t, FluidOptions::new(crate::hydro::eos::GammaLaw { gamma: mi.gamma }, 1e-10).with_reconstruction(rec), prim, crate::spacetime::z4c::Z4cParams::default(), 0.1, true).expect("the fluid");
    f.set_excision(10.0, MICHEL_EXCISION, [0.0; 3]);
    f
}

/// The mean relative error |ρ/ρ_exact − 1| over the cells of the measured shell ([`MICHEL_SHELL`]).
pub fn michel_error(f: &crate::hydro::fluid_tree::FluidTree) -> f64 {
    let mi = michel();
    let shell = |x: [f64; 3]| {
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        (MICHEL_SHELL.0..=MICHEL_SHELL.1).contains(&r).then_some(r)
    };
    let num = f.composite_sum(|fl, q, _| shell(fl.centre_of(q)).map_or(0.0, |r| (fl.q[q][0] / mi.rho(r) - 1.0).abs()));
    let den = f.composite_sum(|fl, q, _| if shell(fl.centre_of(q)).is_some() { 1.0 } else { 0.0 });
    num / den
}

/// The circularly polarised Alfvén wave of Del Zanna et al. 2007 (sec. 4.1) along the unit vector `n` (in the x–y
/// plane: n = (cos θ, sin θ, 0)), wave number `k`: in the frame (x' along n, y' = ẑ × n, z) B' = B₀ (1, η cos kx',
/// η sin kx'), v' = −v_A (0, B'^y, B'^z)/B₀, ρ, p uniform, Γ-law; it moves along n at v_A (their eq. 85), so at time
/// t the state is the initial one at x − v_A t n. The vector potential (a gauge with A_x' = 0):
/// A' = (0, −ηB₀ cos(kx')/k, B₀ y' − ηB₀ sin(kx')/k).
#[derive(Clone, Copy, Debug)]
pub struct AlfvenWave {
    pub rho: f64,
    pub p: f64,
    pub b0: f64,
    pub eta: f64,
    pub gamma: f64,
    pub theta: f64,
    pub k: f64,
}

impl AlfvenWave {
    /// The Alfvén speed (Del Zanna et al. 2007, eq. 85).
    pub fn speed(&self) -> f64 {
        let h = 1.0 + self.gamma / (self.gamma - 1.0) * self.p / self.rho;
        let kk = self.rho * h + self.b0 * self.b0 * (1.0 + self.eta * self.eta);
        let va2 = 2.0 * self.b0 * self.b0 / kk / (1.0 + (1.0 - (2.0 * self.eta * self.b0 * self.b0 / kk).powi(2)).sqrt());
        va2.sqrt()
    }

    fn frame(&self, x: [f64; 3], t: f64) -> (f64, f64) {
        let (c, s) = (self.theta.cos(), self.theta.sin());
        (x[0] * c + x[1] * s - self.speed() * t, -x[0] * s + x[1] * c)
    }

    /// The primitives (ρ, v^x, v^y, v^z, p) at `x`, time `t`.
    pub fn prim(&self, x: [f64; 3], t: f64) -> [f64; 5] {
        let (xp, _) = self.frame(x, t);
        let va = self.speed();
        let (vyp, vz) = (-va * self.eta * (self.k * xp).cos(), -va * self.eta * (self.k * xp).sin());
        let (c, s) = (self.theta.cos(), self.theta.sin());
        [self.rho, -vyp * s, vyp * c, vz, self.p]
    }

    /// The magnetic field (B^x, B^y, B^z) at `x`, time `t`.
    pub fn field(&self, x: [f64; 3], t: f64) -> [f64; 3] {
        let (xp, _) = self.frame(x, t);
        let (byp, bz) = (self.eta * self.b0 * (self.k * xp).cos(), self.eta * self.b0 * (self.k * xp).sin());
        let (c, s) = (self.theta.cos(), self.theta.sin());
        [self.b0 * c - byp * s, self.b0 * s + byp * c, bz]
    }

    /// The vector potential (A_x, A_y, A_z) at `x` (time 0).
    pub fn potential(&self, x: [f64; 3]) -> [f64; 3] {
        let (xp, yp) = self.frame(x, 0.0);
        let ayp = -self.eta * self.b0 * (self.k * xp).cos() / self.k;
        let az = self.b0 * yp - self.eta * self.b0 * (self.k * xp).sin() / self.k;
        let (c, s) = (self.theta.cos(), self.theta.sin());
        [-ayp * s, ayp * c, az]
    }
}

/// The closed form of the tabulated-EOS convergence tests: a cold polytrope p_c = K ρ^Γ_c (K = 100, Γ_c = 2) plus an
/// ideal-gas thermal part p_th = (Γ_th − 1) ρ ε_th, ε_th = a T (1 + Y_e) (Γ_th = 1.75, a = 10⁻², T in MeV): ln p
/// and ln ε are not linear in (ln ρ, ln T, Y_e), so the trilinear interpolation of a table of it is not exact.
pub const EOS_MODEL: crate::hydro::eos::tabulated::model::IdealModel = crate::hydro::eos::tabulated::model::IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-2 };

/// The ranges of the convergence tables: ρ ∈ [10⁻⁶, 10⁻²], T ∈ [0.1, 10] MeV, Y_e ∈ [0.05, 0.55] (cold and thermal
/// parts both important).
pub const EOS_TABLE_RANGES: [(f64, f64); 3] = [(1e-6, 1e-2), (0.1, 10.0), (0.05, 0.55)];

/// A table of [`EOS_MODEL`] with 2^s times the intervals of the coarsest (64 in ln ρ, 32 in ln T, 10 in Y_e:
/// Δ ln ρ = Δ ln T = 0.144 · 2^−s, ΔY_e = 0.05 · 2^−s), the cold slice at 0.1 MeV.
pub fn eos_table(s: u32) -> crate::hydro::eos::tabulated::Table {
    use crate::hydro::eos::tabulated::{NodeValues, Table};
    let m = 1usize << s;
    let [r, t, y] = EOS_TABLE_RANGES;
    let axes = [(r.0.ln(), r.1.ln(), 64 * m + 1), (t.0.ln(), t.1.ln(), 32 * m + 1), (y.0, y.1, 10 * m + 1)];
    Table::from_fn(axes, 0.0, t.0, "convergence test: polytrope + thermal", |rho, t, ye| {
        let (p, eps) = EOS_MODEL.p_eps(rho, t, ye);
        let (chi, kappa) = EOS_MODEL.chi_kappa(rho, t, ye);
        NodeValues { p, eps, chi, kappa, mu_nu: EOS_MODEL.mu_nu(rho, ye) }
    })
    .expect("a valid table")
}

/// 2000 fixed points (ρ, T, Y_e) inside [`EOS_TABLE_RANGES`], at least 2 % of each range from its edges: a Halton
/// sequence in bases 2, 3, 5 (deterministic and evenly spread, so that every table sees the same points).
pub fn eos_table_points() -> Vec<(f64, f64, f64)> {
    let halton = |mut i: usize, b: usize| {
        let (mut f, mut r) = (1.0, 0.0);
        while i > 0 {
            f /= b as f64;
            r += f * (i % b) as f64;
            i /= b;
        }
        r
    };
    let inner = |u: f64| 0.02 + 0.96 * u;
    let [r, t, y] = EOS_TABLE_RANGES;
    (1..=2000)
        .map(|i| {
            let x = r.0.ln() + inner(halton(i, 2)) * (r.1.ln() - r.0.ln());
            let lt = t.0.ln() + inner(halton(i, 3)) * (t.1.ln() - t.0.ln());
            let z = y.0 + inner(halton(i, 5)) * (y.1 - y.0);
            (x.exp(), lt.exp(), z)
        })
        .collect()
}

/// The exact h and c_s² of [`EOS_MODEL`] at (ρ, T, Y_e): h = 1 + ε + p/ρ, c_s² = (χ + p κ/ρ²)/h.
pub fn eos_model_h_cs2(rho: f64, t: f64, ye: f64) -> (f64, f64) {
    let (p, eps) = EOS_MODEL.p_eps(rho, t, ye);
    let (chi, kappa) = EOS_MODEL.chi_kappa(rho, t, ye);
    let h = 1.0 + eps + p / rho;
    (h, (chi + p * kappa / (rho * rho)) / h)
}

/// The Alfvén wave of the GRMHD convergence tests on the refinement tree: Del Zanna et al.'s parameters (ρ = p = B₀ =
/// η = 1, Γ = 4/3) along n = (1, 2, 0)/√5 with wavelength 2 (k = π).
pub const ALFVEN_TREE: AlfvenWave = AlfvenWave { rho: 1.0, p: 1.0, b0: 1.0, eta: 1.0, gamma: 4.0 / 3.0, theta: 1.1071487177940904, k: std::f64::consts::PI };

/// The duration of the tree's Alfvén-wave runs: the outer boundary is not the wave's, and what it sets off (at the
/// fast speed, below 0.9) does not reach the measured region |x|, |y|, |z| ≤ 0.5 by then.
pub const ALFVEN_TREE_TIME: f64 = 0.2;

/// The Alfvén wave ([`ALFVEN_TREE`]) on the refinement-tree fluid with the magnetic field (constrained transport,
/// MC + HLLE, Cowling, flat): one level of `n0` points per side on [−1, 1]³, the fluid's outer ghosts held, the
/// magnetic state's extrapolated linearly (IllinoisGRMHD's outer boundary; held, the field there drifts from the
/// fluid's and the recovery next to the boundary fails at n = 65), no Φ damping and no limits.
pub fn alfven_tree(n0: usize) -> crate::hydro::fluid_tree::FluidTree {
    alfven_tree_outer(n0, crate::hydro::mhd::OuterPotential::Extrapolate)
}

/// [`alfven_tree`] with the outer boundary `outer` of the vector potential.
pub fn alfven_tree_outer(n0: usize, outer: crate::hydro::mhd::OuterPotential) -> crate::hydro::fluid_tree::FluidTree {
    use crate::hydro::fluid_options::FluidOptions;
    use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
    let w = ALFVEN_TREE;
    let h0 = 2.0 / (n0 - 1) as f64;
    let mut t = crate::mesh::refinement_tree::RefinedTree::new(vec![vec![(Z4cGrid::new(n0, h0, Z4cBoundary::Sommerfeld), [0.0; 3])]]).expect("a valid tree");
    t.fill_from_adm(|_| FLAT);
    let mut f = crate::hydro::fluid_tree::FluidTree::new(t, FluidOptions::new(crate::hydro::eos::GammaLaw { gamma: w.gamma }, 1e-10), move |x| w.prim(x, 0.0), crate::spacetime::z4c::Z4cParams::default(), 0.1, true).expect("the fluid");
    let params = crate::hydro::mhd::MhdParams { outer, ..crate::hydro::mhd::MhdParams::plain(0.0) };
    f.enable_mhd(params, move |x, _| w.potential(x)).expect("the field");
    f
}

/// The mean |v^z − v^z_exact| at time `t` over the cells of a one-level tree in |x|, |y|, |z| ≤ 0.5.
pub fn alfven_error_tree(f: &crate::hydro::fluid_tree::FluidTree, t: f64) -> f64 {
    let inside = |x: [f64; 3]| x.iter().all(|v| v.abs() <= 0.5);
    let num = f.composite_sum(|fl, q, _| {
        let x = fl.centre_of(q);
        if inside(x) { (fl.q[q][3] - ALFVEN_TREE.prim(x, t)[3]).abs() } else { 0.0 }
    });
    let den = f.composite_sum(|fl, q, _| if inside(fl.centre_of(q)) { 1.0 } else { 0.0 });
    num / den
}

/// The radial F-mode of the standard TOV star (K = 100, Γ = 2, ρ_c = 1.28 × 10⁻³: M = 1.400, M/R = 0.15) with the
/// spacetime fixed (Cowling), in kHz, from the linear equation of its radial modes (`benchmarks/tools/tov_cowling_modes.py`).
/// Nonlinear codes: 2.701 (2D) and 2.696 (3D) in Font et al. 2002 (Phys. Rev. D 65, 084024, Table I), 2.684 in arXiv:1011.3010, which cites 2.706.
pub const TOV_F_COWLING_KHZ: f64 = 2.6861;

/// The first overtones H1, H2, H3 of the same star in kHz, spacetime fixed, from the same calculation.
pub const TOV_OVERTONES_COWLING_KHZ: [f64; 3] = [4.5494, 6.3411, 8.1078];

/// Where the test star's H1/F is sought: 1.69 with the spacetime fixed; about 2.7 coupled to Einstein's equations.
pub const H1_OVER_F_COWLING: [f64; 2] = [1.3, 2.1];
pub const H1_OVER_F_COUPLED: [f64; 2] = [2.2, 3.2];

/// The same star's F-mode coupled to Einstein's equations, in kHz: 1.442 from linear perturbation theory (Font et al.
/// 2002, Table II; their 3D code 1.450). arXiv:1011.3010 cites 1.458.
pub const TOV_F_COUPLED_KHZ: f64 = 1.442;

/// The unit of time G M_sun/c³ in s.
pub const TIME_UNIT_S: f64 = crate::hydro::eos::LENGTH_UNIT_CGS / crate::hydro::eos::C_CGS;

/// The standard TOV star on two fixed levels centred on it: level 0 of spacing 2`hf` and half-width 20, level 1 of
/// spacing `hf` and half-width 10 (the star's isotropic radius is 8.1), the fluid Γ = 2 (MC + HLLE, ρ_atm = 10⁻¹⁰)
/// with a radial velocity v^i = `amp` x^i/R inside the star (R its isotropic radius) to excite the F-mode; the
/// spacetime fixed if `cowling`, else evolving with Z4c (κ₁ = 0.02 of the defaults, Kreiss–Oliger 0.1).
pub fn tov_tree(hf: f64, cowling: bool, amp: f64) -> crate::hydro::fluid_tree::FluidTree {
    use crate::hydro::fluid_options::FluidOptions;
    use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
    let tov = crate::hydro::fluid3d::Tov::solve(100.0, 2.0, 1.28e-3);
    let r_star = tov.radius_isotropic;
    let n0 = (40.0 / (2.0 * hf)).round() as usize + 1;
    let n1 = (20.0 / hf).round() as usize + 1;
    let boxes = vec![vec![(Z4cGrid::new(n0, 2.0 * hf, Z4cBoundary::Sommerfeld), [0.0; 3])], vec![(Z4cGrid::new(n1, hf, Z4cBoundary::Sommerfeld), [0.0; 3])]];
    let mut t = crate::mesh::refinement_tree::RefinedTree::new(boxes).expect("a valid tree");
    t.fill_from_adm(|x| tov.at(x).0);
    let prim = move |x: [f64; 3]| {
        let mut q = tov.at(x).1;
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        if r < r_star {
            for a in 0..3 {
                q[a + 1] += amp * x[a] / r_star;
            }
        }
        q
    };
    crate::hydro::fluid_tree::FluidTree::new(t, FluidOptions::new(crate::hydro::eos::GammaLaw { gamma: 2.0 }, 1e-10), prim, crate::spacetime::z4c::Z4cParams::default(), 0.1, cowling).expect("the fluid")
}

/// The squared residual of the least-squares fit of a polynomial of degree `drift` in time plus Σ_k (c_k cos ω_k t + d_k sin ω_k t).
fn sinusoid_residual(t: &[f64], y: &[f64], w: &[f64], drift: usize) -> f64 {
    let n = drift + 1 + 2 * w.len();
    let span = t[t.len() - 1];
    let basis = |tk: f64| {
        let mut f: Vec<f64> = (0..=drift).map(|p| (tk / span).powi(p as i32)).collect();
        for &wk in w {
            f.push((wk * tk).cos());
            f.push((wk * tk).sin());
        }
        f
    };
    // normal equations, then Gaussian elimination with partial pivoting
    let mut m = vec![vec![0.0f64; n]; n];
    let mut r = vec![0.0f64; n];
    for (&tk, &yk) in t.iter().zip(y) {
        let f = basis(tk);
        for i in 0..n {
            r[i] += f[i] * yk;
            for j in 0..n {
                m[i][j] += f[i] * f[j];
            }
        }
    }
    for c in 0..n {
        let piv = (c..n).max_by(|&i, &j| m[i][c].abs().total_cmp(&m[j][c].abs())).unwrap();
        m.swap(c, piv);
        r.swap(c, piv);
        for i in c + 1..n {
            let f = m[i][c] / m[c][c];
            for j in c..n {
                m[i][j] -= f * m[c][j];
            }
            r[i] -= f * r[c];
        }
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        x[i] = (r[i] - (i + 1..n).map(|j| m[i][j] * x[j]).sum::<f64>()) / m[i][i];
    }
    t.iter().zip(y).map(|(&tk, &yk)| (yk - basis(tk).iter().zip(&x).map(|(f, x)| f * x).sum::<f64>()).powi(2)).sum()
}

/// The minimum of `f` on [a, b]: a scan of n + 1 points, then golden-section refinement around the best.
fn scan_minimum(f: impl Fn(f64) -> f64, lo: f64, hi: f64, n: usize) -> f64 {
    let best = (0..=n).map(|i| lo + (hi - lo) * i as f64 / n as f64).min_by(|&a, &b| f(a).total_cmp(&f(b))).unwrap();
    let step = (hi - lo) / n as f64;
    let (mut a, mut b) = (best - step, best + step);
    let g = 0.5 * (5f64.sqrt() - 1.0);
    for _ in 0..60 {
        let (c, d) = (b - g * (b - a), a + g * (b - a));
        if f(c) < f(d) { b = d } else { a = c }
    }
    0.5 * (a + b)
}

/// The frequency (in the code's units, cycles per unit time) of the dominant oscillation of the series (t_k, y_k):
/// the ω that minimises the least-squares residual of y ≈ a + b t + c cos ωt + d sin ωt (a linear drift allowed), by
/// a scan over ω from 0.5 to 6 cycles over the series followed by golden-section refinement.
pub fn dominant_frequency(t: &[f64], y: &[f64]) -> f64 {
    let span = t[t.len() - 1] - t[0];
    let two_pi = 2.0 * std::f64::consts::PI;
    scan_minimum(|w| sinusoid_residual(t, y, &[w], 1), 0.5 * two_pi / span, 6.0 * two_pi / span, 400) / two_pi
}

/// The frequencies (cycles per unit time) of a fundamental and its first overtone fitted together with a cubic drift, the
/// fundamental sought within 40 % of `guess` (a coarse star's drift is larger than its oscillation and not linear), the
/// overtone between `ratio` times the fundamental ([`H1_OVER_F_COWLING`], [`H1_OVER_F_COUPLED`]). One sinusoid alone is pulled off the fundamental by the overtone (by 0.55 % over two periods of the star of [`tov_tree`]).
pub fn fundamental_and_overtone(t: &[f64], y: &[f64], guess: f64, ratio: [f64; 2]) -> [f64; 2] {
    let two_pi = 2.0 * std::f64::consts::PI;
    let mut w = [scan_minimum(|v| sinusoid_residual(t, y, &[v], 3), 0.6 * two_pi * guess, 1.4 * two_pi * guess, 160), 0.0];
    for round in 0..40 {
        let (lo, hi, n) = if round == 0 { (ratio[0] * w[0], ratio[1] * w[0], 160) } else { (0.97 * w[1], 1.03 * w[1], 12) };
        w[1] = scan_minimum(|v| sinusoid_residual(t, y, &[w[0], v], 3), lo, hi, n);
        w[0] = scan_minimum(|v| sinusoid_residual(t, y, &[v, w[1]], 3), 0.97 * w[0], 1.03 * w[0], 12);
    }
    w.map(|v| v / two_pi)
}

/// A frequency in the code's units (per G M_sun/c³) in kHz.
pub fn to_khz(f: f64) -> f64 {
    f / TIME_UNIT_S / 1e3
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The Michel solution: the two constants hold along it, the flow is subsonic outside r_c and supersonic
    /// inside, and the Valencia velocity of the infalling gas is subluminal and points inward.
    #[test]
    fn michel_solution_is_consistent() {
        let mi = Michel::new(1.0, 4.0 / 3.0, 8.0, 1.0);
        for &r in &[1.8, 2.0, 3.0, 5.0, 7.9, 8.0, 8.1, 12.0] {
            let u = mi.u(r);
            assert!(mi.bernoulli(r, u).abs() < 1e-12, "r {r}: {}", mi.bernoulli(r, u));
            let q = mi.prim([r, 0.0, 0.0]);
            let (g, _, _, _) = kerr_schild_schwarzschild(1.0)([r, 0.0, 0.0]);
            let v2 = g[0] * q[1] * q[1];
            assert!(v2 < 0.5 && q[1] < 0.0, "r {r}: v {}", q[1]);
            // the 4-velocity is normalised: with W = 1/√(1 − v²), u^t = W/α and u^r = W (v^r − β^r/α) = −u
            let (_, _, alpha, beta) = kerr_schild_schwarzschild(1.0)([r, 0.0, 0.0]);
            let w = 1.0 / (1.0 - v2).sqrt();
            assert!((w * (q[1] - beta[0] / alpha) + u).abs() < 1e-12, "r {r}: u^r {} against {}", w * (q[1] - beta[0] / alpha), -u);
            // sound speed against u relative to the static observer: subsonic outside r_c
            let theta = mi.k * q[0].powf(mi.gamma - 1.0);
            let a2 = mi.gamma * theta / mi.enthalpy(q[0]);
            let uc2 = u * u / (1.0 - 2.0 / r + u * u);
            if (r - 8.0).abs() > 0.05 {
                assert_eq!(uc2 < a2, r > 8.0, "r {r}: {uc2} {a2}");
            }
        }
    }

    /// The Kerr–Schild data: K = γ^ij K_ij = 2mα³(1 + 3m/r)/r² (the known trace) and the lapse and shift of the
    /// stationary metric.
    #[test]
    fn kerr_schild_trace() {
        let adm = kerr_schild_schwarzschild(1.0);
        for x in [[3.0, 0.0, 0.0], [1.2, -2.0, 0.7]] {
            let (g, k, a, b) = adm(x);
            let gi = crate::spacetime::z4c::inverse(&g);
            let tr: f64 = (0..6).map(|q| gi[q] * k[q] * if [1, 2, 4].contains(&q) { 2.0 } else { 1.0 }).sum();
            let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
            assert!((tr - 2.0 * a.powi(3) * (1.0 + 3.0 / r) / (r * r)).abs() < 1e-14, "{tr}");
            assert!((a * a * (1.0 + 2.0 / r) - 1.0).abs() < 1e-14 && (b[0] * x[1] - b[1] * x[0]).abs() < 1e-14);
        }
    }

    /// The limit of the F-mode test's fit: the exact modes of the star (F, H1, H2, H3; amplitudes of the central density as a velocity
    /// v ∝ r excites them, from `tov_cowling_modes.py`) over five periods, undamped and with the overtones damped within three periods.
    #[test]
    fn the_fmode_fit_on_the_exact_modes() {
        let khz = |f: f64| f * 1e3 * TIME_UNIT_S;
        let modes = [(TOV_F_COWLING_KHZ, 1.0), (TOV_OVERTONES_COWLING_KHZ[0], 0.310), (TOV_OVERTONES_COWLING_KHZ[1], 0.071), (TOV_OVERTONES_COWLING_KHZ[2], 0.013)];
        let period = 1.0 / khz(TOV_F_COWLING_KHZ);
        // the two modes of the fit alone: exact
        for periods in [2.0, 3.0, 5.0] {
            let t: Vec<f64> = (0..).map(|k| 0.25 * k as f64).take_while(|&t| t <= periods * period).collect();
            let y: Vec<f64> = t.iter().map(|&t| 1.0 + 1e-3 * t + modes[..2].iter().map(|(f, a)| a * (2.0 * std::f64::consts::PI * khz(*f) * t).sin()).sum::<f64>()).collect();
            let f = fundamental_and_overtone(&t, &y, 1.1 / period, H1_OVER_F_COWLING).map(to_khz);
            println!("two modes, {periods} periods: {f:?}, one sinusoid {:.4}", to_khz(dominant_frequency(&t, &y)));
            assert!((f[0] / modes[0].0 - 1.0).abs() < 1e-5 && (f[1] / modes[1].0 - 1.0).abs() < 1e-5, "{f:?}");
        }
        for tau in [f64::INFINITY, 3.0 * period] {
            let t: Vec<f64> = (0..).map(|k| 0.25 * k as f64).take_while(|&t| t <= 5.0 * period).collect();
            let y: Vec<f64> = t.iter().map(|&t| modes.iter().enumerate().map(|(i, (f, a))| a * (2.0 * std::f64::consts::PI * khz(*f) * t).sin() * if i > 0 { (-t / tau).exp() } else { 1.0 }).sum()).collect();
            let f = fundamental_and_overtone(&t, &y, 1.1 / period, H1_OVER_F_COWLING).map(to_khz);
            let one = to_khz(dominant_frequency(&t, &y));
            println!("exact modes, overtones damped over {tau:.0}: F {:.4} ({:+.2} %), H1 {:.4} ({:+.2} %); one sinusoid {one:.4} ({:+.2} %)", f[0], 100.0 * (f[0] / modes[0].0 - 1.0), f[1], 100.0 * (f[1] / modes[1].0 - 1.0), 100.0 * (one / modes[0].0 - 1.0));
            assert!((f[0] / modes[0].0 - 1.0).abs() < 4e-3 && (f[1] / modes[1].0 - 1.0).abs() < 4e-3, "{f:?}");
        }
    }

    /// The frequency fit recovers the frequency of a drifting, noisy oscillation with an overtone.
    #[test]
    fn dominant_frequency_of_a_known_signal() {
        let t: Vec<f64> = (0..600).map(|k| k as f64 * 0.25).collect();
        let f0 = 1.0 / 75.0;
        let y: Vec<f64> = t.iter().map(|&s| 1.0 + 1e-4 * s + 0.01 * (2.0 * std::f64::consts::PI * f0 * s + 0.3).cos() + 0.002 * (2.0 * std::f64::consts::PI * 1.68 * f0 * s).sin()).collect();
        let f = dominant_frequency(&t, &y);
        assert!((f / f0 - 1.0).abs() < 0.01, "{f} vs {f0}");
        assert!((to_khz(1.0 / 75.0) - 2.707).abs() < 2e-3, "{}", to_khz(1.0 / 75.0));
    }

    /// The Alfvén wave's potential gives its field (centred differences of A), and B is divergence-free.
    #[test]
    fn alfven_wave_potential_gives_the_field() {
        let w = AlfvenWave { rho: 1.0, p: 1.0, b0: 1.0, eta: 1.0, gamma: 4.0 / 3.0, theta: 2f64.atan(), k: 1.3 };
        let x = [0.3, -0.7, 0.2];
        let e = 1e-5;
        let d = |a: usize, c: usize| {
            let mut xp = x;
            let mut xm = x;
            xp[a] += e;
            xm[a] -= e;
            (w.potential(xp)[c] - w.potential(xm)[c]) / (2.0 * e)
        };
        let curl = [d(1, 2) - d(2, 1), d(2, 0) - d(0, 2), d(0, 1) - d(1, 0)];
        let b = w.field(x, 0.0);
        for a in 0..3 {
            assert!((curl[a] - b[a]).abs() < 1e-8, "{curl:?} vs {b:?}");
        }
    }
}
