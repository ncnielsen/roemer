//! `[initial_data] kind = "light_pulse"` (item S2 of the plan): the pulse of [`crate::packet`] at t = 0, with the
//! constraints solved (conformally flat, maximal slice, `initial_data::solve_with_momentum`), on every box.
//!
//! Two solves: a fine one (spacing 0.25 out to 32 by default) where the light is, and a coarse one (spacing 1 out to
//! 128) for the far field, blended smoothly between r = 18 and 24 (plan, section 4). Each box point takes ψ and Ā_ij
//! from the solves by sixth-order Lagrange interpolation (exact where a box point is a solve point); outside the
//! coarse solve ψ = 1 + M/2r, Ā = 0. Then γ_ij = ψ⁴δ_ij, K_ij = ψ⁻²Ā_ij, α = 1 or ψ⁻² (`[gauge] initial`),
//! β = 0, and the field E^i = ψ⁻⁶Ē^i, B^i = ψ⁻⁶B̄^i with (Ē, B̄) the flat-space pulse evaluated at each box point.
//!
//! The boxes must carry the field: the run file's `[light]` table supplies the matter (`Maxwell`, or
//! `MaxwellCleaning` with `cleaning = true`).

use crate::packet::Packet;
use numerical_relativity::initial_data::einstein_maxwell::MomentumData;
use numerical_relativity::initial_data::poisson::PoissonMethod;
use numerical_relativity::initial_data::punctures::InitialLapse;
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::run::registry::{FillCx, InitialData, KeySpec, KeyType};
use std::sync::{Arc, Mutex};

/// The keys of `[initial_data] kind = "light_pulse"`.
pub const KEYS: &[KeySpec] = &[
    KeySpec { name: "amplitude", ty: KeyType::Number, doc: "A, the strength (required)" },
    KeySpec { name: "kappa", ty: KeyType::Number, doc: "κ in [−1, 1], the rotation: J = κ J_max, −κ the mirror image (default 1)" },
    KeySpec { name: "sigma", ty: KeyType::Number, doc: "σ, the pulse's length (default 2)" },
    KeySpec { name: "r0", ty: KeyType::Number, doc: "where the pulse starts (default 4σ)" },
    KeySpec { name: "omega", ty: KeyType::Number, doc: "ω, the frequency (default 1)" },
    KeySpec { name: "fine_spacing", ty: KeyType::Number, doc: "spacing of the fine solve (default 0.25)" },
    KeySpec { name: "fine_extent", ty: KeyType::Number, doc: "half-width of the fine solve (default 32)" },
    KeySpec { name: "coarse_spacing", ty: KeyType::Number, doc: "spacing of the coarse solve (default 1)" },
    KeySpec { name: "coarse_extent", ty: KeyType::Number, doc: "half-width of the coarse solve (default 128)" },
    KeySpec { name: "blend", ty: KeyType::Numbers, doc: "[r1, r2]: fine solve inside r1, coarse outside r2 (default [18, 24])" },
    KeySpec { name: "single_solve", ty: KeyType::Bool, doc: "only the fine solve (ψ = 1 + M/2r outside it; default false)" },
    KeySpec { name: "solver", ty: KeyType::Text, doc: "\"multigrid\" (default), \"cg\", or \"gpu\" (conjugate gradients on the GPU, equal to \"cg\")" },
    KeySpec { name: "tolerance", ty: KeyType::Number, doc: "of the Hamiltonian constraint's fixed-point iteration (default 1e-9)" },
    KeySpec { name: "max_iterations", ty: KeyType::Integer, doc: "of that iteration (default 200)" },
];

/// How the Poisson problems are solved.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Solver {
    Multigrid,
    ConjugateGradient,
    Gpu,
}

/// One constraint solve on a cube about the origin.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SolveGrid {
    pub spacing: f64,
    pub extent: f64,
}

impl SolveGrid {
    /// Points per side: 2·extent/spacing + 1.
    pub fn points(&self) -> usize {
        2 * (self.extent / self.spacing).round() as usize + 1
    }
}

/// The data's settings.
#[derive(Clone, Debug, PartialEq)]
pub struct LightPulse {
    pub packet: Packet,
    pub fine: SolveGrid,
    /// `None`: the fine solve alone.
    pub coarse: Option<SolveGrid>,
    pub blend: [f64; 2],
    pub solver: Solver,
    pub tolerance: f64,
    pub max_iterations: usize,
}

/// A solve's result on its grid.
pub struct Solved {
    pub grid: SolveGrid,
    pub data: MomentumData,
}

/// The solutions of an outer solve's Poisson problems (V^x, V^y, V^z, U, and ψ − 1 at its last step), and the
/// source of that last step, for the boundary values of a solve inside it (and its source next to them).
pub struct Outer {
    pub grid: SolveGrid,
    pub fields: Vec<Vec<f64>>,
}

impl Outer {
    /// Problem `slot`'s solution at x (sixth-order interpolation; the free-space fall-off would be wrong only
    /// outside the outer cube, which holds the inner one).
    pub fn value(&self, slot: usize, x: [f64; 3]) -> f64 {
        let f = &self.fields[slot];
        interpolate6::<1>(&|q| [f[q]], self.grid.points(), self.grid.spacing, x).map_or(0.0, |v| v[0])
    }
}

/// The solves, made once per run (a regrid fills the boxes again from them).
pub struct Solves {
    pub fine: Solved,
    pub coarse: Option<Solved>,
}

impl Solves {
    /// The mass of the data: the fine solve's (its volume integral holds all the light).
    pub fn mass(&self) -> f64 {
        self.fine.data.adm_mass
    }
}

impl LightPulse {
    /// From the `[initial_data]` table (keys checked by the registry).
    pub fn from_table(t: &toml::Table) -> Result<Self, String> {
        let num = |k: &str, d: Option<f64>| -> Result<f64, String> {
            match t.get(k) {
                Some(v) => v.as_float().or(v.as_integer().map(|i| i as f64)).ok_or_else(|| format!("{k} must be a number")),
                None => d.ok_or_else(|| format!("{k} is required")),
            }
        };
        let amplitude = num("amplitude", None)?;
        let kappa = num("kappa", Some(1.0))?;
        let sigma = num("sigma", Some(2.0))?;
        let r0 = num("r0", Some(4.0 * sigma))?;
        let omega = num("omega", Some(1.0))?;
        if !(amplitude >= 0.0 && amplitude.is_finite()) {
            return Err(format!("amplitude = {amplitude}: use A ≥ 0"));
        }
        if !(-1.0..=1.0).contains(&kappa) {
            return Err(format!("kappa = {kappa}: κ lies in [−1, 1] (J = κ J_max; −κ is the mirror image)"));
        }
        if !(sigma > 0.0 && r0 > 0.0 && omega > 0.0) {
            return Err(format!("sigma = {sigma}, r0 = {r0}, omega = {omega}: all must be positive"));
        }
        let fine = SolveGrid { spacing: num("fine_spacing", Some(0.25))?, extent: num("fine_extent", Some(32.0))? };
        let single = t.get("single_solve").and_then(|v| v.as_bool()).unwrap_or(false);
        let coarse = SolveGrid { spacing: num("coarse_spacing", Some(1.0))?, extent: num("coarse_extent", Some(128.0))? };
        let blend = match t.get("blend").and_then(|v| v.as_array()) {
            Some(a) => {
                let v: Vec<f64> = a.iter().filter_map(|x| x.as_float().or(x.as_integer().map(|i| i as f64))).collect();
                if v.len() != 2 {
                    return Err("blend = [r1, r2]: two radii".into());
                }
                [v[0], v[1]]
            }
            None => [18.0, 24.0],
        };
        for (what, g) in [("fine", fine), ("coarse", coarse)] {
            if !(g.spacing > 0.0 && g.extent >= 4.0 * g.spacing) {
                return Err(format!("{what}_spacing = {}, {what}_extent = {}: a positive spacing and an extent of at least four spacings", g.spacing, g.extent));
            }
            let r = g.extent / g.spacing;
            if (r - r.round()).abs() > 1e-9 * r.max(1.0) {
                return Err(format!("{what}_extent = {} is not a whole number of spacings ({})", g.extent, g.spacing));
            }
        }
        if !single {
            if !(0.0 < blend[0] && blend[0] < blend[1]) {
                return Err(format!("blend = [{}, {}]: 0 < r1 < r2", blend[0], blend[1]));
            }
            if blend[1] + 4.0 * fine.spacing > fine.extent {
                return Err(format!("blend = [{}, {}]: the fine solve (out to {}) must reach four of its points beyond r2 (its Ā_ij is exact only there)", blend[0], blend[1], fine.extent));
            }
            if coarse.extent < fine.extent {
                return Err(format!("coarse_extent = {} is smaller than fine_extent = {}", coarse.extent, fine.extent));
            }
        }
        let solver = match t.get("solver").and_then(|v| v.as_str()).unwrap_or("multigrid") {
            "multigrid" => Solver::Multigrid,
            "cg" => Solver::ConjugateGradient,
            "gpu" => Solver::Gpu,
            s => return Err(format!("solver = \"{s}\": one of \"multigrid\", \"cg\", \"gpu\"")),
        };
        let tolerance = num("tolerance", Some(1e-9))?;
        let max_iterations = t.get("max_iterations").and_then(|v| v.as_integer()).map_or(200, |i| i as usize);
        Ok(Self { packet: Packet { amplitude, omega, sigma, r0, kappa }, fine, coarse: (!single).then_some(coarse), blend, solver, tolerance, max_iterations })
    }

    /// One constraint solve. Its Poisson problems come in a fixed order (`initial_data::solve_with_momentum_using`):
    /// V^x, V^y, V^z, U, then ψ − 1 at every fixed-point step. Their boundary values are the free-space expansion,
    /// or, with `outer`, the outer solve's solutions of the same problems interpolated to this solve's boundary (as
    /// the puncture solver nests its boxes), so that the two solves differ by their discretisation only and the
    /// blend between them converges. With `keep`, the solutions are returned too (for a solve inside this one).
    pub fn solve_on(&self, g: SolveGrid, outer: Option<&Outer>, keep: bool) -> Result<(Solved, Option<Outer>), String> {
        use numerical_relativity::initial_data::einstein_maxwell::solve_with_momentum_using;
        use numerical_relativity::initial_data::poisson::{free_space_boundary, solve_dirichlet, DirichletSystem};
        let (n, h, p) = (g.points(), g.spacing, self.packet);
        let em = move |x: [f64; 3]| p.fields(0.0, x);
        let mut gpu = match self.solver {
            Solver::Gpu => {
                if !numerical_relativity_gpu::gpu_available() {
                    return Err("solver = \"gpu\": no GPU device".into());
                }
                Some(numerical_relativity_gpu::poisson::GpuPoisson::new(n, h)?)
            }
            _ => None,
        };
        let method = match self.solver {
            Solver::Multigrid => PoissonMethod::Multigrid,
            _ => PoissonMethod::ConjugateGradient,
        };
        let mut kept: Vec<Vec<f64>> = vec![Vec::new(); 6];
        let mut call = 0usize;
        // the points two and three layers inside the faces: the solve's Ā_ij there comes from W on the boundary
        // layers, whose derivatives `initial_data` sets to zero, so the Hamiltonian constraint's source is wrong
        // there; inside an outer solve it is taken from the outer solve's source instead
        let band: Vec<usize> = match outer {
            None => Vec::new(),
            Some(_) => (0..n * n * n)
                .filter(|&p| {
                    let ii = [p / (n * n), (p / n) % n, p % n];
                    let depth = ii.iter().map(|&i| i.min(n - 1 - i)).min().unwrap_or(0);
                    (2..=3).contains(&depth)
                })
                .collect(),
        };
        let coord = |i: usize| (i as f64 - 0.5 * (n as f64 - 1.0)) * h;
        // the tolerance and iteration limit of every linear solve, as in `initial_data::solve_with_momentum`
        let poisson = |f_in: &[f64]| -> Result<Vec<f64>, String> {
            let slot = call.min(4);
            call += 1;
            let patched;
            let f: &[f64] = match outer {
                Some(o) if slot == 4 => {
                    let mut g = f_in.to_vec();
                    for &p in &band {
                        g[p] = o.value(5, [coord(p / (n * n)), coord((p / n) % n), coord(p % n)]);
                    }
                    patched = g;
                    &patched
                }
                _ => f_in,
            };
            let phi = {
                let free;
                let nested;
                let boundary: &dyn Fn([f64; 3]) -> f64 = match outer {
                    None => {
                        free = free_space_boundary(f, n, h);
                        &free
                    }
                    Some(o) => {
                        nested = move |x: [f64; 3]| o.value(slot, x);
                        &nested
                    }
                };
                match gpu.as_mut() {
                    Some(gp) => gp.solve(&DirichletSystem::new(f, n, h, boundary), 1e-13, 20_000)?.phi,
                    None => solve_dirichlet(f, n, h, boundary, 1e-13, 20_000, method).phi,
                }
            };
            if keep {
                kept[slot] = phi.clone();
                if slot == 4 {
                    kept[5] = f.to_vec();
                }
            }
            Ok(phi)
        };
        let data = solve_with_momentum_using(n, h, em, self.tolerance, self.max_iterations, poisson)?;
        if data.psi.iter().any(|v| !v.is_finite() || *v <= 0.0) {
            return Err(format!("the constraint solve on {n}³ points (spacing {h}) did not converge (ψ not finite or not positive)"));
        }
        Ok((Solved { grid: g, data }, keep.then_some(Outer { grid: g, fields: kept })))
    }

    /// Both solves: the coarse one first, then the fine one inside it.
    pub fn solve(&self) -> Result<Solves, String> {
        match self.coarse {
            None => Ok(Solves { fine: self.solve_on(self.fine, None, false)?.0, coarse: None }),
            Some(c) => {
                let (coarse, outer) = self.solve_on(c, None, true)?;
                let outer = outer.expect("kept");
                let fine = self.solve_on(self.fine, Some(&outer), false)?.0;
                Ok(Solves { fine, coarse: Some(coarse) })
            }
        }
    }

    /// The weight of the fine solve at radius r: 1 inside r1, 0 outside r2, a quintic step between (twice
    /// continuously differentiable).
    pub fn fine_weight(&self, r: f64) -> f64 {
        if self.coarse.is_none() {
            return 1.0;
        }
        let [a, b] = self.blend;
        let s = ((r - a) / (b - a)).clamp(0.0, 1.0);
        1.0 - s * s * s * (10.0 - 15.0 * s + 6.0 * s * s)
    }

    /// ψ and Ā_ij at x from the solves (blended).
    pub fn conformal(&self, s: &Solves, x: [f64; 3]) -> (f64, [f64; 6]) {
        let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        let far = |m: f64| (1.0 + m / (2.0 * r.max(1e-12)), [0.0; 6]);
        let w = self.fine_weight(r);
        let from = |sv: &Solved| -> Option<(f64, [f64; 6])> {
            let v = interpolate6::<7>(&|q| {
                let a = sv.data.a_bar[q];
                [sv.data.psi[q], a[0], a[1], a[2], a[3], a[4], a[5]]
            }, sv.grid.points(), sv.grid.spacing, x)?;
            Some((v[0], [v[1], v[2], v[3], v[4], v[5], v[6]]))
        };
        let fine = || from(&s.fine).unwrap_or_else(|| far(s.mass()));
        match &s.coarse {
            None => fine(),
            Some(c) => {
                let coarse = || from(c).unwrap_or_else(|| far(c.data.adm_mass));
                if w >= 1.0 {
                    fine()
                } else if w <= 0.0 {
                    coarse()
                } else {
                    let (pf, af) = fine();
                    let (pc, ac) = coarse();
                    (w * pf + (1.0 - w) * pc, std::array::from_fn(|k| w * af[k] + (1.0 - w) * ac[k]))
                }
            }
        }
    }

    /// The ADM fields (γ_ij, K_ij, α, β^i) at x.
    pub fn adm(&self, s: &Solves, x: [f64; 3], lapse: InitialLapse) -> ([f64; 6], [f64; 6], f64, [f64; 3]) {
        let (psi, a) = self.conformal(s, x);
        let p4 = psi.powi(4);
        let alpha = match lapse {
            InitialLapse::One => 1.0,
            InitialLapse::PreCollapsed => 1.0 / (psi * psi),
        };
        ([p4, 0.0, 0.0, p4, 0.0, p4], a.map(|v| v / (psi * psi)), alpha, [0.0; 3])
    }

    /// The field (E^i, B^i) = ψ⁻⁶(Ē^i, B̄^i) at x.
    pub fn field(&self, s: &Solves, x: [f64; 3]) -> ([f64; 3], [f64; 3]) {
        let (psi, _) = self.conformal(s, x);
        let p6 = psi.powi(6);
        let (e, b) = self.packet.fields(0.0, x);
        (e.map(|v| v / p6), b.map(|v| v / p6))
    }

    /// Fill every box of `r` from the solves.
    pub fn fill(&self, r: &mut RefinedTree, s: &Solves, lapse: InitialLapse) -> Result<(), String> {
        if !r.levels.iter().flatten().all(|n| n.grid.has_maxwell()) {
            return Err("the boxes carry no electromagnetic field: add the table [light] to the run file".into());
        }
        r.fill_from_adm(|x| self.adm(s, x, lapse));
        r.fill_em(|x| self.field(s, x));
        Ok(())
    }

    /// The angular momentum of the data, (1/8π)∮ Ā_ij φ^i n^j dA on the coordinate sphere of `radius` (inside the
    /// solve's cube), from solve `s`: independent of ψ (K_ij = ψ⁻²Ā_ij, s^j = ψ⁻²n^j, dA = ψ⁴ r² dΩ), and equal
    /// to the flat J of the light by the momentum constraint.
    pub fn surface_spin(sv: &Solved, radius: f64, n_theta: usize) -> f64 {
        let q = numerical_relativity::analysis::sphere::SphereQuadrature::new(radius, n_theta);
        q.nodes
            .iter()
            .map(|node| {
                let x = node.x;
                let a = interpolate6::<6>(&|p| sv.data.a_bar[p], sv.grid.points(), sv.grid.spacing, x).unwrap_or([f64::NAN; 6]);
                let ph = [-x[1], x[0], 0.0];
                let n = x.map(|v| v / radius);
                let mut s = 0.0;
                for i in 0..3 {
                    for j in 0..3 {
                        s += a[numerical_relativity::spacetime::z4c::sym6(i, j)] * ph[i] * n[j];
                    }
                }
                node.weight * s * radius * radius
            })
            .sum::<f64>()
            / (8.0 * std::f64::consts::PI)
    }
}

/// Six-point Lagrange interpolation in each direction of `f` (values per point index) on the centred grid of n³
/// points and spacing h; `None` outside the grid (the stencil is shifted inward at its edges).
pub fn interpolate6<const K: usize>(f: &(dyn Fn(usize) -> [f64; K] + Sync), n: usize, h: f64, x: [f64; 3]) -> Option<[f64; K]> {
    let half = 0.5 * (n as f64 - 1.0) * h;
    if x.iter().any(|v| v.abs() > half * (1.0 + 1e-12)) {
        return None;
    }
    let (mut w, mut i0) = ([[0.0; 6]; 3], [0usize; 3]);
    for a in 0..3 {
        let s = x[a] / h + 0.5 * (n as f64 - 1.0);
        let b = ((s.floor() as isize) - 2).clamp(0, n as isize - 6) as usize;
        i0[a] = b;
        for i in 0..6 {
            w[a][i] = (0..6).filter(|&m| m != i).map(|m| (s - (b + m) as f64) / (i as f64 - m as f64)).product();
        }
    }
    let mut out = [0.0; K];
    for i in 0..6 {
        for j in 0..6 {
            for k in 0..6 {
                let v = f(((i0[0] + i) * n + i0[1] + j) * n + i0[2] + k);
                let c = w[0][i] * w[1][j] * w[2][k];
                for q in 0..K {
                    out[q] += c * v[q];
                }
            }
        }
    }
    Some(out)
}

/// What a run records of its solves (the attribute `light_pulse` of the output, written by the light observers).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Summary {
    /// The mass from the fine solve's volume integral, and from the coarse one's.
    pub mass: f64,
    pub mass_coarse: Option<f64>,
    /// J by the surface integral on the fine solve at 0.8 of its half-width ([`LightPulse::surface_spin`]).
    pub spin_surface: f64,
    /// Fixed-point iterations of the fine solve.
    pub iterations: usize,
}

impl Summary {
    pub fn of(s: &Solves) -> Self {
        Self { mass: s.mass(), mass_coarse: s.coarse.as_ref().map(|c| c.data.adm_mass), spin_surface: LightPulse::surface_spin(&s.fine, 0.8 * s.fine.grid.extent, 24), iterations: s.fine.data.iterations }
    }
}

/// The summaries of the solves made in this process, by settings: the observers are built with their own copy of
/// the initial data (without the solves), and read the run's values here.
static SUMMARIES: Mutex<Vec<(LightPulse, Summary)>> = Mutex::new(Vec::new());

/// The summary of the solves for `pulse`, if this process made them.
pub fn summary_of(pulse: &LightPulse) -> Option<Summary> {
    SUMMARIES.lock().ok()?.iter().rev().find(|(p, _)| p == pulse).map(|(_, s)| *s)
}

/// The initial data as the registry's piece: the settings and, once filled, the solves.
pub struct LightPulseData {
    pub pulse: LightPulse,
    pub solves: Mutex<Option<Arc<Solves>>>,
}

impl LightPulseData {
    /// The solves (made on first use, then kept).
    pub fn solves(&self) -> Result<Arc<Solves>, String> {
        let mut g = self.solves.lock().map_err(|_| "the light pulse's solves: a thread panicked".to_string())?;
        if let Some(s) = g.as_ref() {
            return Ok(s.clone());
        }
        let s = Arc::new(self.pulse.solve()?);
        if let Ok(mut all) = SUMMARIES.lock() {
            all.push((self.pulse.clone(), Summary::of(&s)));
        }
        *g = Some(s.clone());
        Ok(s)
    }
}

impl InitialData for LightPulseData {
    fn describe(&self) -> String {
        let p = &self.pulse.packet;
        let (u, j) = p.energy_and_spin();
        let solves = match self.pulse.coarse {
            Some(c) => format!(
                "solves {}³ (spacing {}) and {}³ (spacing {}), blended between r = {} and {}",
                self.pulse.fine.points(),
                self.pulse.fine.spacing,
                c.points(),
                c.spacing,
                self.pulse.blend[0],
                self.pulse.blend[1]
            ),
            None => format!("one solve {}³ (spacing {})", self.pulse.fine.points(), self.pulse.fine.spacing),
        };
        format!("a light pulse, A = {}, κ = {}, σ = {}, r0 = {}, ω = {} (flat U = {u:.5}, J = {j:.5}); constraints solved: {solves}", p.amplitude, p.kappa, p.sigma, p.r0, p.omega)
    }
    fn fill_tree(&self, r: &mut RefinedTree, cx: &FillCx) -> Result<(), String> {
        // (before the solves, which take time)
        if !r.levels.iter().flatten().all(|n| n.grid.has_maxwell()) {
            return Err("the boxes carry no electromagnetic field: add the table [light] to the run file".into());
        }
        let s = self.solves()?;
        self.pulse.fill(r, &s, cx.lapse)
    }
    fn as_any(&self) -> Option<&dyn std::any::Any> {
        Some(self)
    }
}

/// The registry's build function.
pub fn build(t: &toml::Table) -> Result<Box<dyn InitialData>, String> {
    Ok(Box::new(LightPulseData { pulse: LightPulse::from_table(t)?, solves: Mutex::new(None) }))
}
