//! The rest-mass budget of a refined fluid run: every intervention of the fluid counted, with the
//! rest mass it removes or adds, the matter that leaves through the outer boundary and what moving boxes change.
//!
//! Why. A run of the merger benchmark lost about 10⁻³ of its rest mass by the merger and its outputs could not say where
//! it went. The rest mass M = Σ D h³ over the
//! composite grid (every box's cells not under a finer box's active cells; on level 0 its outer layers too,
//! [`crate::hydro::fluid_tree::FluidTree::rest_mass`]) changes only where something replaces the conserved variables, so
//! together these terms close its budget:
//!
//! ΔM = −outflow + Σ_paths mass + regrid + remainder,
//!
//! with the remainder at round-off (test `the_rest_mass_budget_closes`) unless something is not accounted for. The
//! restriction and the refluxing are conservative by construction (they move rest mass between levels, never off the
//! composite grid), so they have no term of their own: a remainder above round-off would show they are not.
//!
//! **The paths** ([`Path`]): the end-of-step recovery of every cell (`CellFluid::update_primitives`) decides what
//! the cell holds next. The paths that give the atmosphere (excision, covered and strong-field resets, τ below its lowest value, a
//! failure below `reset_below`, the floor) replace the conserved variables by the atmosphere's; a cell is counted
//! when that changed them, and their rest mass changes by the difference of D. The cold recovery (D below
//! `cold_below`, or any density where α < 0.2) and the cap on |S| change the primitives only (the pressure and the
//! speed), not D: they are counted, with no rest mass. With `[fluid.atmosphere] failed_recovery = "keep_density"`
//! a failure below `reset_below` keeps D and recomputes S and τ from its corrected primitives
//! ([`crate::hydro::fluid3d::FailedRecovery`]): counted under `reset_below`, with no rest mass (D is not touched). The cap is counted apart from the path that follows it (mostly
//! a failed recovery, so a reset or the cold recovery): such a cell counts under both. Covered cells are counted although they are not on the
//! composite grid (the restriction replaces them); every other path counts only composite cells. Recoveries at the
//! Runge–Kutta stages are not counted here (the attributes `covered_resets` and `strong_field_resets` count those).
//!
//! **Zeroed face fluxes** (`Valencia::face_flux`: a flux that is not finite is zero): counted at every stage, with
//! the first face's position. Both cells see the same zero, so the rest mass is unchanged; the pressure on that face
//! is lost.
//!
//! **Outflow**: the time integral of the rest-mass flux through the faces of level 0's active region (the
//! Runge–Kutta weighted sum Δt (F⁽⁰⁾/6 + F⁽¹⁾/6 + 2F⁽²⁾/3) h² over those faces), positive outwards.
//!
//! **Regrid**: the change of M when boxes move, merge or are rebuilt (`FluidTree::follow_to`), measured as M after
//! minus M before.
//!
//! **The prolongation's fall-back** ([`crate::hydro::prolong_fallback`]) changes no rest mass and has no term: its child
//! cells are counted beside the budget ([`FluidBudget::fell_back`], [`FluidBudget::parents_value`]) for the run's log, each time a
//! box's ghost cells, or the cells it gains when it moves, are filled.
//!
//! **Computational equivalence on the GPU.** Every sum runs in a fixed order the GPU's kernels follow: per box, per
//! path, rows over the last index, planes over the middle one, the box over the first ([`reduce_box`]); boxes folded
//! into the run's total in (level, index) order at the end of each coarse step.

/// What acted on a cell's recovery. `code()` is the value of the GPU's `PATH_` constants (0: nothing).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Path {
    /// A failed recovery in a covered cell, reset to the atmosphere ([`crate::hydro::fluid_cells::CellFluid::covered`]).
    Covered,
    /// A failed recovery in the strong field (√γ above `strong_sqrt_gamma`, or within 1.2 horizon radii).
    Strong,
    /// The hydro-excision (inside the horizon: α below `excision_lapse`, or a failed recovery there).
    Excised,
    /// τ at or below the lowest a state of the equation of state can have (zero, or −s D with a table of energy shift s;
    /// `Eos::tau_min`) above the floor's threshold, taken as atmosphere.
    TauNonPositive,
    /// A failed recovery with D below `reset_below`, reset to the atmosphere; with `failed_recovery = "keep_density"`
    /// corrected with D kept (S and τ recomputed from the corrected primitives): counted, with no rest mass.
    ResetBelow,
    /// The cold recovery of a failed recovery with D below `cold_below`.
    Cold,
    /// The cold recovery of a failed recovery at any density where α < 0.2 (`fluid3d::COLLAPSED_LAPSE`).
    ColdCollapsed,
    /// |S| ≥ τ + D, capped just below; counted apart from the path that follows (mostly a failed recovery: a capped
    /// state needs W of order 10⁵), so a cell can count here and under another path.
    MomentumCap,
    /// The atmosphere floor: D at or below the threshold (100 ρ_atm), or a recovered ρ below ρ_atm: density set to
    /// ρ_atm(x), velocity zeroed.
    Floor,
}

/// The number of paths.
pub const PATHS: usize = 9;

/// The bit of a cell's code that says the recovery capped |S| (the GPU's `CAPPED`); the low bits hold the path.
pub const CAPPED: u8 = 16;

impl Path {
    pub const ALL: [Path; PATHS] = [Path::Covered, Path::Strong, Path::Excised, Path::TauNonPositive, Path::ResetBelow, Path::Cold, Path::ColdCollapsed, Path::MomentumCap, Path::Floor];

    /// The column name of the path in the `fluid_interventions` series.
    pub fn name(self) -> &'static str {
        ["covered", "strong_field", "excised", "tau_nonpositive", "reset_below", "cold", "cold_collapsed", "momentum_cap", "floor"][self as usize]
    }

    /// In words, for the log.
    pub fn describe(self) -> &'static str {
        [
            "failed recovery in a covered cell reset to the atmosphere",
            "failed recovery in the strong field reset to the atmosphere",
            "fluid held at the atmosphere inside the horizon (excision)",
            "energy tau below the lowest of the equation of state (0; with a table minus its energy shift times D) taken as atmosphere",
            "failed recovery below reset_below (reset to the atmosphere; with failed_recovery = keep_density corrected, D kept)",
            "cold recovery (D below cold_below)",
            "cold recovery where the lapse is below 0.2",
            "momentum |S| capped below tau + D",
            "atmosphere floor (density set to rho_atm, velocity zeroed)",
        ][self as usize]
    }

    /// The code of the GPU kernels (`PATH_COVERED` = 1 …; 0: nothing acted).
    pub fn code(self) -> u8 {
        self as u8 + 1
    }

    /// The path of a code, None for 0.
    pub fn of_code(c: u8) -> Option<Path> {
        (c >= 1 && c as usize <= PATHS).then(|| Self::ALL[c as usize - 1])
    }

    /// Whether a cell's `code` (path in the low bits, [`CAPPED`]) counts for this path.
    pub fn matches(self, code: u8) -> bool {
        match self {
            Path::MomentumCap => code & CAPPED != 0,
            _ => code & (CAPPED - 1) == self.code(),
        }
    }

    /// Whether the path gives the atmosphere (replaces the conserved variables, so it can change the rest mass).
    pub fn resets(self) -> bool {
        !matches!(self, Path::Cold | Path::ColdCollapsed | Path::MomentumCap)
    }
}

/// The counters and rest-mass terms (cumulative from the start of the run, kept in checkpoints through the output).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct FluidBudget {
    /// Cells per path ([`Path`] order).
    pub cells: [u64; PATHS],
    /// Rest mass added per path (negative: removed), Σ ΔD h³ over the composite grid.
    pub mass: [f64; PATHS],
    /// Face fluxes set to zero (not finite), counted at every stage.
    pub zero_fluxes: u64,
    /// The first zeroed face: (t at the start of the coarse step, x, y, z of the face's centre).
    pub first_zero_flux: Option<[f64; 4]>,
    /// Rest mass that left through level 0's outer faces (negative: entered).
    pub outflow: f64,
    /// Rest mass added by moving, merging or rebuilding boxes.
    pub regrid: f64,
    /// Child cells filled with the `mc` prolongation that fell back to a lower order: to the minmod slopes, or to the
    /// parent's value.
    pub fell_back: u64,
    /// Of those, the ones that took the parent's value (first order).
    pub parents_value: u64,
}

impl FluidBudget {
    /// Add a box's counters (the fold of the end of a coarse step, in (level, index) order).
    pub fn add(&mut self, o: &FluidBudget) {
        for p in 0..PATHS {
            self.cells[p] += o.cells[p];
            self.mass[p] += o.mass[p];
        }
        self.zero_fluxes += o.zero_fluxes;
        if self.first_zero_flux.is_none() {
            self.first_zero_flux = o.first_zero_flux;
        }
        self.outflow += o.outflow;
        self.regrid += o.regrid;
        self.fell_back += o.fell_back;
        self.parents_value += o.parents_value;
    }

    /// Failed recoveries reset to the atmosphere (or, with `failed_recovery = "keep_density"`, corrected): the paths
    /// `covered`, `strong_field`, `tau_nonpositive` and `reset_below`.
    pub fn failed_resets(&self) -> u64 {
        [Path::Covered, Path::Strong, Path::TauNonPositive, Path::ResetBelow].iter().map(|p| self.cells[*p as usize]).sum()
    }

    /// For the log: the cells that fell back or were reset, None if there are none. `resets`: whether this run counts
    /// its resets (not with a magnetic field).
    pub fn fall_back_text(&self, resets: bool) -> Option<String> {
        let mut parts = Vec::new();
        if self.fell_back > 0 {
            parts.push(format!("{} ghost cells fell back to a lower order ({} to the minmod slopes, {} to the parent's value)", self.fell_back, self.fell_back - self.parents_value, self.parents_value));
        }
        if resets && self.failed_resets() > 0 {
            parts.push(format!("{} failed recoveries reset", self.failed_resets()));
        }
        (!parts.is_empty()).then(|| parts.join(", "))
    }

    /// The sum of the paths' rest mass, in path order.
    pub fn interventions(&self) -> f64 {
        let mut s = 0.0;
        for m in self.mass {
            s += m;
        }
        s
    }

    /// The counters as text that reads back to values computationally equivalent to them, identical to the last bit
    /// ([`FluidBudget::parse`]), for checkpoints.
    pub fn to_text(&self) -> String {
        let mut v: Vec<String> = self.cells.iter().map(|c| c.to_string()).collect();
        v.extend(self.mass.iter().map(|m| format!("{:?}", m.to_bits())));
        v.push(self.zero_fluxes.to_string());
        v.push(match self.first_zero_flux {
            Some(f) => f.iter().map(|x| format!("{}", x.to_bits())).collect::<Vec<_>>().join(":"),
            None => "-".into(),
        });
        v.push(self.outflow.to_bits().to_string());
        v.push(self.regrid.to_bits().to_string());
        v.push(self.fell_back.to_string());
        v.push(self.parents_value.to_string());
        v.join(" ")
    }

    /// [`FluidBudget::to_text`] read back (before 0.14 without the two counts of the fall-back: zero then).
    pub fn parse(s: &str) -> Option<Self> {
        let w: Vec<&str> = s.split_whitespace().collect();
        if w.len() != 2 * PATHS + 4 && w.len() != 2 * PATHS + 6 {
            return None;
        }
        let mut b = FluidBudget::default();
        for p in 0..PATHS {
            b.cells[p] = w[p].parse().ok()?;
            b.mass[p] = f64::from_bits(w[PATHS + p].parse().ok()?);
        }
        b.zero_fluxes = w[2 * PATHS].parse().ok()?;
        b.first_zero_flux = match w[2 * PATHS + 1] {
            "-" => None,
            f => {
                let x: Vec<f64> = f.split(':').map(|v| v.parse().ok().map(f64::from_bits)).collect::<Option<_>>()?;
                (x.len() == 4).then(|| [x[0], x[1], x[2], x[3]])?.into()
            }
        };
        b.outflow = f64::from_bits(w[2 * PATHS + 2].parse().ok()?);
        b.regrid = f64::from_bits(w[2 * PATHS + 3].parse().ok()?);
        if let [fell, parent] = w[2 * PATHS + 4..] {
            (b.fell_back, b.parents_value) = (fell.parse().ok()?, parent.parse().ok()?);
        }
        Some(b)
    }

    /// One line for the log: the cells and rest mass per path that acted, the outflow, the regrids, the zeroed
    /// fluxes.
    pub fn summary(&self) -> String {
        let mut parts: Vec<String> = Path::ALL
            .iter()
            .filter(|p| self.cells[**p as usize] > 0)
            .map(|p| format!("{} {} cells ({:+.3e})", p.name(), self.cells[*p as usize], self.mass[*p as usize]))
            .collect();
        parts.push(format!("outflow {:.3e}", self.outflow));
        parts.push(format!("regrid {:+.3e}", self.regrid));
        if self.zero_fluxes > 0 {
            let at = self.first_zero_flux.map_or(String::new(), |f| format!(", first at t = {} ({:.3}, {:.3}, {:.3})", f[0], f[1], f[2], f[3]));
            parts.push(format!("zeroed fluxes {}{at}", self.zero_fluxes));
        }
        parts.join(", ")
    }
}

/// The interval between two cumulative budgets (`now` − `then`).
pub fn interval(now: &FluidBudget, then: &FluidBudget) -> FluidBudget {
    FluidBudget {
        cells: std::array::from_fn(|p| now.cells[p] - then.cells[p]),
        mass: std::array::from_fn(|p| now.mass[p] - then.mass[p]),
        zero_fluxes: now.zero_fluxes - then.zero_fluxes,
        first_zero_flux: if then.first_zero_flux.is_none() { now.first_zero_flux } else { None },
        outflow: now.outflow - then.outflow,
        regrid: now.regrid - then.regrid,
        fell_back: now.fell_back - then.fell_back,
        parents_value: now.parents_value - then.parents_value,
    }
}

/// The columns of the `fluid_interventions` series.
pub fn columns() -> Vec<String> {
    let mut c: Vec<String> = ["t", "rest_mass", "change", "outflow", "regrid"].map(String::from).to_vec();
    for p in Path::ALL {
        c.push(format!("{}_cells", p.name()));
    }
    for p in Path::ALL {
        c.push(format!("{}_mass", p.name()));
    }
    c.push("zero_fluxes".into());
    c.push("remainder".into());
    c
}

/// A row of the `fluid_interventions` series: at `t` with rest mass `m`, the interval `d` since the last row with
/// rest mass `m_last`. The remainder is ΔM − (−outflow + Σ paths + regrid).
pub fn row(t: f64, m: f64, m_last: f64, d: &FluidBudget) -> Vec<f64> {
    let change = m - m_last;
    let mut r = vec![t, m, change, d.outflow, d.regrid];
    r.extend(d.cells.iter().map(|c| *c as f64));
    r.extend(d.mass.iter().copied());
    r.push(d.zero_fluxes as f64);
    r.push(change - (-d.outflow + d.interventions() + d.regrid));
    r
}

/// The per-box sums of the end-of-step recovery, in the GPU's order: per path P and cell (i, j, k) of a box of `nc`
/// cells per side, rows over k, planes over j, the box over i (each from +0.0, cells skipped, not added as zero). A
/// cell whose `code[p]` matches P ([`Path::matches`]) is counted where `composite[p]` (or for covered cells everywhere); its `dm[p]`
/// (the change of D, densitized) is added where `composite[p]`, except for the cap's count. Returns per path (cells, Σ dm).
pub fn reduce_box(nc: usize, code: &[u8], dm: &[f64], composite: &dyn Fn(usize) -> bool) -> [(u64, f64); PATHS] {
    let mut out = [(0u64, 0.0f64); PATHS];
    if code.iter().all(|c| *c == 0) {
        return out;
    }
    for (pi, path) in Path::ALL.iter().enumerate() {
        let mut box_m = 0.0;
        let mut box_c = 0u64;
        for i in 0..nc {
            let mut plane_m = 0.0;
            let mut plane_c = 0.0;
            for j in 0..nc {
                let (mut row_m, mut row_c) = (0.0, 0.0);
                for k in 0..nc {
                    let p = (i * nc + j) * nc + k;
                    if !path.matches(code[p]) {
                        continue;
                    }
                    let comp = composite(p);
                    if comp || *path == Path::Covered {
                        row_c += 1.0;
                    }
                    // (the cap changes no D: a capped cell's rest mass belongs to the path that followed)
                    if comp && *path != Path::MomentumCap {
                        row_m += dm[p];
                    }
                }
                plane_m += row_m;
                plane_c += row_c;
            }
            box_m += plane_m;
            box_c += plane_c as u64;
        }
        out[pi] = (box_c, box_m);
    }
    out
}

/// The rows of the outflow through the faces of a box's active region (level 0): for axis a, side (low, high) and
/// i (the next axis, a + 1), the sum over j (axis a + 2) of the rest-mass flux through the face, from +0.0 (the GPU's
/// `fc_boundary_rows`). `faces[a][p]` the flux through the low face of cell p along a, `g` the ghost layers.
pub fn boundary_rows(faces: &crate::hydro::fluid_cells::Faces, nc: usize, g: usize) -> Vec<f64> {
    let m = nc - 2 * g;
    let mut rows = vec![0.0; 6 * m];
    for a in 0..3 {
        let (b, d) = ((a + 1) % 3, (a + 2) % 3);
        for side in 0..2 {
            for i in 0..m {
                let mut s = 0.0;
                for j in 0..m {
                    let mut c = [0usize; 3];
                    c[a] = if side == 0 { g } else { nc - g };
                    c[b] = g + i;
                    c[d] = g + j;
                    s += faces[a][(c[0] * nc + c[1]) * nc + c[2]][0];
                }
                rows[(a * 2 + side) * m + i] = s;
            }
        }
    }
    rows
}

/// The outflow of one stage from [`boundary_rows`]: Σ over the high faces minus Σ over the low ones (each face
/// summed over its rows from +0.0), times the stage's weight and h², (w h²) · net.
pub fn stage_outflow(rows: &[f64], weight: f64, h: f64) -> f64 {
    let m = rows.len() / 6;
    let mut net = 0.0;
    for a in 0..3 {
        for side in 0..2 {
            let mut fs = 0.0;
            for i in 0..m {
                fs += rows[(a * 2 + side) * m + i];
            }
            if side == 0 {
                net -= fs;
            } else {
                net += fs;
            }
        }
    }
    weight * (h * h) * net
}

/// The global centre of the low face along `axis` of cell `p` of a box (`nc` cells per side, spacing `h`, centre
/// `origin`): for the first zeroed flux.
pub fn face_centre(nc: usize, h: f64, origin: [f64; 3], axis: usize, p: usize) -> [f64; 3] {
    let c = [p / (nc * nc), (p / nc) % nc, p % nc];
    std::array::from_fn(|a| origin[a] + (c[a] as f64 + if a == axis { 0.0 } else { 0.5 } - 0.5 * nc as f64) * h)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_budget_reads_back_bit_for_bit() {
        let mut b = FluidBudget::default();
        b.cells[3] = 7;
        b.mass[8] = -1.234567890123e-9;
        b.mass[0] = 0.1 + 0.2;
        b.zero_fluxes = 3;
        b.first_zero_flux = Some([1.5, -0.25, 0.0, 3.0]);
        b.outflow = 1e-12 / 3.0;
        b.regrid = -0.0;
        (b.fell_back, b.parents_value) = (48, 16);
        let back = FluidBudget::parse(&b.to_text()).unwrap();
        assert_eq!(back.to_text(), b.to_text());
        assert_eq!(back.regrid.to_bits(), (-0.0f64).to_bits());
        assert!(FluidBudget::parse(&FluidBudget::default().to_text()).unwrap() == FluidBudget::default());
        assert!(FluidBudget::parse("1 2 3").is_none());
        // the text of a checkpoint before 0.14: everything but the two counts
        let words: Vec<String> = b.to_text().split(' ').map(String::from).collect();
        let old = FluidBudget::parse(&words[..words.len() - 2].join(" ")).unwrap();
        assert_eq!(old, FluidBudget { fell_back: 0, parents_value: 0, ..b.clone() });
        assert_eq!(b.fall_back_text(true).unwrap(), "48 ghost cells fell back to a lower order (32 to the minmod slopes, 16 to the parent's value), 7 failed recoveries reset");
        assert_eq!((FluidBudget { fell_back: 0, ..old }).fall_back_text(false), None);
        for (k, p) in Path::ALL.iter().enumerate() {
            assert_eq!(Path::of_code(p.code()), Some(*p));
            assert_eq!(*p as usize, k);
        }
        assert_eq!(Path::of_code(0), None);
        assert_eq!(columns().len(), row(0.0, 1.0, 1.0, &b).len());
    }
}

/// A small refined star on which every path of the budget acts (the test `the_rest_mass_budget_closes`, and the GPU's
/// emulated test against it): the unstable star of the unstable-star reproduction (ρ_c = 7.993e-3, Γ = 2, K = 100) on three levels (h = 1,
/// 0.5, 0.25, 25 points each), coupled to Z4c unless `cowling`, the atmosphere's fallbacks at the benchmark's
/// densities (`reset_below` 10⁻⁶, `cold_below` 10⁻⁴); the lapse lowered to a tenth within 1 (back to its value at 2) of
/// (0.25, −3.75, 4.25) (for the cold recovery where α < 0.2). [`scenario::force`] then sets the cells that make each
/// path act.
#[doc(hidden)]
pub mod scenario {
    use crate::hydro::fluid3d::{Atmosphere, Tov};
    use crate::hydro::fluid_tree::FluidTree;
    use crate::mesh::refinement_tree::RefinedTree;
    use crate::spacetime::z4c::Z4cParams;
    use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

    /// The centre of the ball where the lapse is lowered.
    pub const LOW_LAPSE: [f64; 3] = [0.25, -3.75, 4.25];
    /// The excision's centre and radius set by [`force`].
    pub const EXCISION: ([f64; 3], f64) = ([0.25, 4.25, 4.25], 0.6);

    /// The coarse steps of Δt = 0.25 the scenario takes: 3 in Cowling, 2 coupled (in a third the gauge has lifted the
    /// lowered lapse above 0.2, and the cold-collapsed matter spread into the coarse level fails to recover there).
    pub fn steps(cowling: bool) -> usize {
        if cowling { 3 } else { 2 }
    }

    /// The tree (see the module).
    pub fn tree(cowling: bool) -> FluidTree {
        tree_with(cowling, crate::hydro::fluid3d::FailedRecovery::Atmosphere)
    }

    /// The tree with the failed recovery's treatment `failed` (`[fluid.atmosphere] failed_recovery`).
    pub fn tree_with(cowling: bool, failed: crate::hydro::fluid3d::FailedRecovery) -> FluidTree {
        let tov = Tov::solve(100.0, 2.0, 7.993e-3);
        let o = [0.0; 3];
        let boxes = [vec![(25, 1.0, o)], vec![(25, 0.5, o)], vec![(25, 0.25, o)]];
        let mut t = RefinedTree::new(boxes.iter().map(|lv| lv.iter().map(|&(n, h, o)| (Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld), o)).collect()).collect()).unwrap();
        t.fill_from_adm(|x| {
            let (mut adm, _) = tov.at(x);
            let r = (0..3).map(|a| (x[a] - LOW_LAPSE[a]).powi(2)).sum::<f64>().sqrt();
            if r < 2.0 {
                adm.2 *= 1.0 - 0.9 * (std::f64::consts::FRAC_PI_2 * (r - 1.0).max(0.0)).cos().powi(2);
            }
            adm
        });
        let atm = Atmosphere { reset_below: Some(1e-6), cold_below: Some(1e-4), failed_recovery: failed, ..Atmosphere::default() };
        let params = Z4cParams::default().with_shift(crate::spacetime::z4c::Shift::gamma_driver(0.25));
        FluidTree::new(t, crate::hydro::fluid_options::FluidOptions::new(crate::hydro::eos::GammaLaw { gamma: 2.0 }, 1e-10).with_atmosphere(atm), |x| tov.at(x).1, params, 0.5, cowling).unwrap()
    }

    /// Set the cells that make each path act, and the excision: on level 1 (h = 0.5, in the atmosphere outside the
    /// star) a cell with τ < 0, unrecoverable cells (|S| ten times τ + D) below `reset_below`, below `cold_below`,
    /// above it in the low-lapse ball and just outside the excised sphere (within 1.2 of its radius), a hot cell with
    /// |S| above τ + D, matter inside the excised sphere (α below the excision lapse 1.0 there), a NaN in a covered
    /// cell; on level 2 a cell with W = 10 toward the centre (superluminal at a face: its flux is zeroed); on level 0
    /// matter flowing in through the ghost cells of the low x face (outflow < 0).
    pub fn force(ft: &mut FluidTree) {
        ft.set_excision(1.0, EXCISION.1, EXCISION.0);
        let f = &mut ft.fluids[1][0];
        let at = |f: &crate::hydro::fluid_cells::CellFluid, x: [f64; 3]| f.cell_at(x).expect("in the box");
        let bad = |d: f64| [d, 10.0 * d, 0.0, 0.0, d];
        let cells: [([f64; 3], [f64; 5]); 5] = [
            ([4.25, -3.75, 0.25], [1e-6, 0.0, 0.0, 0.0, -1e-6]),
            ([4.25, 4.25, 0.25], bad(5e-7)),
            ([-3.75, 4.25, 0.25], bad(5e-5)),
            (LOW_LAPSE, bad(1e-3)),
            ([EXCISION.0[0] + 0.5, EXCISION.0[1] + 0.5, EXCISION.0[2]], bad(1e-3)),
        ];
        // hot cells with |S| above τ + D (from mildly to very hot): capped, then the cold recovery or the reset
        let hot = [(1e-6, 1e-5, 1.05), (1e-6, 1e-4, 1.05), (1e-5, 1e-4, 1.05), (1e-5, 1e-3, 1.05), (1e-6, 1e-5, 1.5), (1e-5, 1e-4, 1.5)];
        let hot = hot.iter().enumerate().map(|(k, &(d, tau, s)): (usize, &(f64, f64, f64))| ([-4.25 + k as f64, -4.25, -4.25], [d, s * (tau + d), 0.0, 0.0, tau]));
        for (x, u) in cells.into_iter().chain(hot) {
            let p = at(f, x);
            let sg = f.sqrt_gamma(p);
            f.u[p] = u.map(|v| v * sg);
        }
        for d in [[0.0, 0.0, 0.0], [0.5, 0.0, 0.0], [0.0, -0.5, 0.0]] {
            let p = at(f, std::array::from_fn(|a| EXCISION.0[a] + d[a]));
            f.set_primitive(p, [1e-6, 0.0, 0.0, 0.0, 1e-9]);
        }
        let mask = ft.covered_mask(1, 0);
        let p = mask.iter().position(|c| *c).expect("covered cells");
        ft.fluids[1][0].u[p] = [f64::NAN; 5];
        // W = 10 toward the centre (the test a_cell_faster_than_light_at_a_face_does_not_stop_the_run)
        let b = &mut ft.fluids[2][0];
        let p = b.idx(6, 12, 12);
        let sg = b.sqrt_gamma(p);
        let gxx = sg.powf(2.0 / 3.0);
        let (w, rho, pr) = (10.0f64, 1e-4, 1e-6);
        let vx = (1.0 - 1.0 / (w * w)).sqrt() / gxx.sqrt();
        let rhw2 = rho * (1.0 + 2.0 * pr / rho) * w * w;
        b.u[p] = [sg * rho * w, sg * rhw2 * gxx * vx, 0.0, 0.0, sg * (rhw2 - pr - rho * w)];
        // inflow through level 0's low x face
        let f0 = &mut ft.fluids[0][0];
        let nc = f0.nc;
        for i in 0..f0.ghost() {
            for j in 0..nc {
                for k in 0..nc {
                    let p = f0.idx(i, j, k);
                    f0.set_primitive(p, [1e-6, 0.3, 0.0, 0.0, 1e-9]);
                }
            }
        }
    }

    /// The cells [`force_table`] makes fail: on level 0 (h = 1) in the atmosphere outside the star (radius about 8).
    pub const TABLE_CELLS: [[f64; 3]; 3] = [[10.5, 0.5, 0.5], [0.5, -10.5, 0.5], [-7.5, 7.5, 0.5]];
    /// Their Y_e (the β-equilibrium of the atmosphere is about 0.05).
    pub const TABLE_YE: f64 = 0.35;

    /// A star from a tabulated EOS for `failed_recovery` with a table (0.10): the synthetic table of the GPU's GF16
    /// (cold polytrope K = 100, Γ = 2 with an ideal-gas thermal part, Γ_th 1.75, a = 10⁻³; 97 × 37 × 23 nodes, the
    /// atmosphere at 0.01 MeV in β-equilibrium), ρ_c = 1.28e-3, on two levels (h = 1, 0.5, 25 points each), coupled to
    /// Z4c unless `cowling`, `reset_below` 10⁻⁶ and `cold_below` 10⁻⁴, the failed recovery's treatment `failed`.
    pub fn table_tree(cowling: bool, failed: crate::hydro::fluid3d::FailedRecovery) -> FluidTree {
        use crate::hydro::eos::tabulated::{model::IdealModel, synthetic};
        use std::sync::OnceLock;
        static T: OnceLock<&'static crate::hydro::eos::tabulated::Table> = OnceLock::new();
        let t = *T.get_or_init(|| Box::leak(Box::new(synthetic(IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 }, [97, 37, 23], 1e-3))));
        let eos = crate::hydro::eos::Eos::Tabulated(crate::hydro::eos::Tabulated::new(t, 0.01, -1.0));
        let tov = Tov::solve_eos(&eos, 0.0, 1.28e-3);
        let o = [0.0; 3];
        let boxes = [vec![(25, 1.0, o)], vec![(25, 0.5, o)]];
        let mut tr = RefinedTree::new(boxes.iter().map(|lv| lv.iter().map(|&(n, h, o)| (Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld), o)).collect()).collect()).unwrap();
        tr.fill_from_adm(|x| tov.at(x).0);
        let atm = Atmosphere { reset_below: Some(1e-6), cold_below: Some(1e-4), failed_recovery: failed, ..Atmosphere::default() };
        FluidTree::new(tr, crate::hydro::fluid_options::FluidOptions::new(eos, 1e-10).with_atmosphere(atm), |x| tov.at(x).1, Z4cParams::default(), 0.1, cowling).unwrap()
    }

    /// Make the [`TABLE_CELLS`] of [`table_tree`] unrecoverable below `reset_below`: D = 5·10⁻⁷, |S| ten times τ + D,
    /// τ = D, Y_e = [`TABLE_YE`] (D Y_e = D · 0.35). Their indices on level 0.
    pub fn force_table(ft: &mut FluidTree) -> Vec<usize> {
        let f = &mut ft.fluids[0][0];
        TABLE_CELLS
            .iter()
            .map(|&x| {
                let p = f.cell_at(x).expect("in the box");
                let sg = f.sqrt_gamma(p);
                let d = 5e-7;
                f.u[p] = [d, 10.0 * d * 2.0, 0.0, 0.0, d].map(|v| v * sg);
                f.dye[p] = f.u[p][0] * TABLE_YE;
                p
            })
            .collect()
    }
}
