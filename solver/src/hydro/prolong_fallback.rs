//! The fall-back of the MC prolongation of the cell fluid ([`Prolongation::Mc`]) where a child has no primitives.
//!
//! The prolongation acts on D, S_i and τ one by one, each child within the range of its parent's neighbourhood. That
//! keeps D and τ positive, but not the three together: at a moving star's surface a child can get more momentum than
//! its energy allows (S² > τ(τ + 2D): no pressure p ≥ 0 and internal energy ε ≥ 0 give it), and the recovery of its
//! primitives fails. The minmod slopes, smaller, met this less often, but have no guarantee either. So after an MC
//! prolongation every child is tried with the plain recovery (below, no repair: no reset, no cold pressure, no capped
//! momentum). Where one child of a parent cell fails, **all** the prolonged children of that parent take the minmod
//! slopes, for every component (D Y_e too); where one still fails, all take the parent's value; and where one fails even
//! with that, all go back to their minmod values. Either way the eight
//! children average to the parent, so conservation holds cell by cell, and where every child recovers (every smooth
//! flow) nothing changes: the results are computationally equivalent (identical to the last bit). The parent's state
//! can lack primitives too, in the child's metric: a thin, cold surface with no energy to spare. Then no step gives
//! primitives to every child, and the minmod values are left to the recovery's own rules.
//!
//! The metric and the magnetic field are those of the state just filled, so what is tried here is what the next recovery
//! does; the pressure's first guess is the child's last one. The GPU's kernels
//! `fc_ghost_check` and `mh_ghost_check` (the trials) and `fc_ghosts` with `bit` (the steps) do the same operations, and
//! `fc_count_fallen` counts the same cells.

use crate::hydro::eos::Eos;
use crate::hydro::fluid::Cons;
use crate::hydro::fluid3d::{lower, Cons5, Metric, Valencia, SYM};
use crate::hydro::fluid_cells::{prolong, prolong_scalar, CellFluid, Prolongation};
use crate::hydro::mhd::{palenzuela, Field3};
use rayon::prelude::*;

impl Valencia<'_> {
    /// Whether the conserved state `u` has primitives without any repair: the recovery of [`Valencia::to_prim_path`]
    /// (with a field `b` that of [`Valencia::to_prim_mhd_t`]) up to its fallbacks, the same operations. A cell near
    /// the floor counts as recovered (it becomes atmosphere whatever its S and τ).
    pub(crate) fn recovers(self, m: &Metric, u: &Cons5, b: Option<&Field3>, p_guess: f64) -> bool {
        let s = [u[1] / m.sqrtg, u[2] / m.sqrtg, u[3] / m.sqrtg];
        let (d, tau) = (u[0] / m.sqrtg, u[4] / m.sqrtg);
        if !(d.is_finite() && tau.is_finite() && s.iter().all(|v| v.is_finite())) {
            return false;
        }
        if d <= self.threshold * self.rho_atm {
            return true;
        }
        if tau <= self.eos.tau_min(d) {
            return false;
        }
        let su: [f64; 3] = std::array::from_fn(|i| (0..3).map(|j| m.gi[SYM[i][j]] * s[j]).sum());
        let s2 = (0..3).map(|i| s[i] * su[i]).sum::<f64>();
        let smag = s2.sqrt();
        if smag > (1.0 - 1e-10) * (tau + d) {
            return false;
        }
        if let Some(b) = b {
            let bl = lower(&m.g, *b);
            let (mut b2, mut bs) = (0.0, 0.0);
            for i in 0..3 {
                b2 += b[i] * bl[i];
                bs += b[i] * s[i];
            }
            if b2 != 0.0 {
                let (eos, ye) = (*self.eos, self.ye);
                let r = palenzuela(d, tau, s2, b2, bs, self.least_x(), |rho, eps| (eps, eos.pressure_y(rho, eps, ye)));
                return matches!(r, Some((_, eps, p, _)) if p > 0.0 && (eps >= 0.0 || !matches!(eos, Eos::GammaLaw(_))));
            }
        }
        self.eos.to_prim_with_floor_y(&Cons { d, s: smag, tau }, p_guess, self.p_min, self.ye).is_ok()
    }
}

/// The parent's cells the children of a box come from: its D, S_i, τ and (with a table) D Y_e by cell index, its
/// cells per side, and the parent cell under the box's cell 0.
pub(crate) struct ParentCells<'a> {
    pub u: &'a dyn Fn(usize) -> Cons5,
    pub dye: Option<&'a dyn Fn(usize) -> f64>,
    pub nc: usize,
    pub off: [usize; 3],
}

impl CellFluid {
    /// Try the children `cells` (just prolonged with MC from `p`; `bc` the cells' field of a magnetised fluid,
    /// `guess` a cell's first guess of the pressure) and fall back by whole parent cells (module text). Returns how
    /// many children fell back at all, and how many of those hold the parent's value at the end
    /// ([`crate::hydro::fluid_budget::FluidBudget::fell_back`], `parents_value`).
    pub(crate) fn fall_back(&mut self, cells: &[usize], p: &ParentCells, bc: Option<&[Field3]>, guess: impl Fn(&Self, usize) -> f64 + Sync) -> (usize, usize) {
        if self.prolongation != Prolongation::Mc {
            return (0, 0);
        }
        let nc = self.nc;
        let failing = |f: &Self, list: &[usize]| -> Vec<usize> {
            let ok: Vec<bool> = list
                .par_iter()
                .map(|&q| {
                    let dye = if f.dye.is_empty() { 0.0 } else { f.dye[q] };
                    f.val_for(q, &f.u[q], dye).recovers(f.metric_at(q), &f.u[q], bc.map(|b| &b[q]), guess(f, q))
                })
                .collect();
            list.iter().zip(ok).filter(|(_, ok)| !ok).map(|(&q, _)| q).collect()
        };
        let bad = failing(self, cells);
        if bad.is_empty() {
            return (0, 0);
        }
        let triple = |q: usize| [q / (nc * nc), (q / nc) % nc, q % nc];
        let parent = |q: usize| triple(q).map(|c| c / 2);
        let groups = |bad: &[usize]| -> std::collections::HashSet<[usize; 3]> { bad.iter().map(|&q| parent(q)).collect() };
        let hit = groups(&bad);
        let minmod: Vec<usize> = cells.iter().copied().filter(|&q| hit.contains(&parent(q))).collect();
        let pc = |q: usize| -> [usize; 3] { std::array::from_fn(|a| p.off[a] + triple(q)[a] / 2) };
        for &q in &minmod {
            let side = triple(q).map(|c| c % 2);
            self.u[q] = prolong(p.u, p.nc, pc(q), side, Prolongation::Minmod);
            if let Some(py) = p.dye {
                self.dye[q] = prolong_scalar(py, p.nc, pc(q), side, Prolongation::Minmod);
            }
        }
        // (only cells of the groups that fell back can fail now; without a failure there the set is empty)
        let hit = groups(&failing(self, &minmod));
        let constant: Vec<usize> = minmod.iter().copied().filter(|&q| hit.contains(&parent(q))).collect();
        let kept: Vec<(Cons5, f64)> = constant.iter().map(|&q| (self.u[q], if self.dye.is_empty() { 0.0 } else { self.dye[q] })).collect();
        for &q in &constant {
            let c = pc(q);
            let i = (c[0] * p.nc + c[1]) * p.nc + c[2];
            self.u[q] = (p.u)(i);
            if let Some(py) = p.dye {
                self.dye[q] = py(i);
            }
        }
        // where the parent's value has no primitives either, the minmod values again
        let hit = groups(&failing(self, &constant));
        let mut back = 0;
        for (&q, (u, dye)) in constant.iter().zip(kept).filter(|(q, _)| hit.contains(&parent(**q))) {
            self.u[q] = u;
            if p.dye.is_some() {
                self.dye[q] = dye;
            }
            back += 1;
        }
        (minmod.len(), constant.len() - back)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hydro::eos::GammaLaw;
    use crate::hydro::fluid3d::Prim5;
    use crate::hydro::fluid_options::FluidOptions;
    use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

    fn flat(n: usize, h: f64) -> Z4cGrid {
        let mut g = Z4cGrid::new(n, h, Z4cBoundary::Sommerfeld);
        g.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
        g
    }

    /// A moving polytropic ball's surface (p = 100 ρ², v^x = 0.15), every child of a box prolonged from its parent:
    /// MC alone leaves children without primitives; after the fall-back every child has them, the children of every
    /// parent cell still average to it, and the groups in which every child recovered are untouched.
    #[test]
    fn the_fall_back_gives_primitives_conserves_and_leaves_the_rest() {
        let rho_atm = 1e-10;
        let star = |x: [f64; 3]| -> Prim5 {
            let r2: f64 = x.iter().map(|c| c * c).sum::<f64>() / (1.9 * 1.9);
            let rho = 8e-3 * (1.0 - r2).max(0.0);
            if rho <= 1e-8 { [rho_atm, 0.0, 0.0, 0.0, 0.0] } else { [rho, 0.15, 0.0, 0.0, 100.0 * rho * rho] }
        };
        let opts = || FluidOptions::new(GammaLaw { gamma: 2.0 }, rho_atm).with_prolongation(Prolongation::Mc);
        let parent = CellFluid::new(&flat(25, 0.25), [0.0; 3], opts(), star);
        let mut f = CellFluid::new(&flat(41, 0.125), [0.0; 3], opts(), star);
        let (nc, off) = (f.nc, [(parent.nc - f.nc / 2) / 2; 3]);
        let pu = |q: usize| parent.u[q];
        let triple = |q: usize| [q / (nc * nc), (q / nc) % nc, q % nc];
        let pc = |q: usize| -> [usize; 3] { std::array::from_fn(|a| off[a] + triple(q)[a] / 2) };
        for q in 0..f.u.len() {
            f.u[q] = prolong(&pu, parent.nc, pc(q), triple(q).map(|c| c % 2), Prolongation::Mc);
        }
        let mc = f.u.clone();
        let fails = |f: &CellFluid| (0..f.u.len()).filter(|&q| !f.val_for(q, &f.u[q], 0.0).recovers(f.metric_at(q), &f.u[q], None, f.q[q][4])).collect::<Vec<_>>();
        let before = fails(&f);
        assert!(!before.is_empty(), "the test's surface gives MC no trouble");
        let all: Vec<usize> = (0..f.u.len()).collect();
        let (fell, constant) = f.fall_back(&all, &ParentCells { u: &pu, dye: None, nc: parent.nc, off }, None, |f, q| f.q[q][4]);
        println!("{} of {} children had no primitives; {fell} took minmod slopes, {constant} of them the parent's value", before.len(), all.len());
        assert!(fell >= before.len() && fell < all.len() / 2 && fell % 8 == 0 && constant % 8 == 0);
        // the counts against the values: a group fell back where one of its children had no primitives, and holds the
        // parent's value where all eight are equal to it (and MC's were not)
        let groups: std::collections::HashSet<[usize; 3]> = before.iter().map(|&q| pc(q)).collect();
        let at = |c: [usize; 3]| pu((c[0] * parent.nc + c[1]) * parent.nc + c[2]);
        let held = groups.iter().filter(|g| (0..f.u.len()).filter(|&q| pc(q) == **g).all(|q| f.u[q] == at(**g))).count();
        assert_eq!((fell, constant), (8 * groups.len(), 8 * held));
        assert!(fails(&f).is_empty(), "children without primitives after the fall-back");
        let touched: std::collections::HashSet<[usize; 3]> = before.iter().map(|&q| pc(q)).collect();
        let mut sum = std::collections::HashMap::<[usize; 3], Cons5>::new();
        for q in 0..f.u.len() {
            if !touched.contains(&pc(q)) {
                assert_eq!(f.u[q].map(f64::to_bits), mc[q].map(f64::to_bits), "a group without a failure changed");
            }
            let s = sum.entry(pc(q)).or_insert([0.0; 5]);
            for v in 0..5 {
                s[v] += 0.125 * f.u[q][v];
            }
        }
        for (c, s) in sum {
            let p = pu((c[0] * parent.nc + c[1]) * parent.nc + c[2]);
            for v in 0..5 {
                assert!((s[v] - p[v]).abs() <= 1e-14 * p[v].abs().max(1e-30), "{c:?}, component {v}: {} against {}", s[v], p[v]);
            }
        }
    }

    /// Where the minmod slopes leave a child without primitives as well (S linear, D and τ uniform, the parent just
    /// inside S² = τ(τ + 2D)), all eight children take the parent's value; where that is outside as well, minmod's.
    #[test]
    fn the_parents_value_then_minmod_again() {
        let opts = || FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-10).with_prolongation(Prolongation::Mc);
        let gas = |_: [f64; 3]| -> Prim5 { [1e-3, 0.0, 0.0, 0.0, 1e-5] };
        let parent = CellFluid::new(&flat(13, 0.5), [0.0; 3], opts(), gas);
        let mut f = CellFluid::new(&flat(13, 0.25), [0.0; 3], opts(), gas);
        let (nc, pnc, off, pc) = (f.nc, parent.nc, [3; 3], [6, 6, 6]);
        let (d, tau) = (1e-3, 1e-5f64);
        let limit = (tau * (tau + 2.0 * d)).sqrt();
        let children: Vec<usize> = (0..8).map(|c| f.idx(6 + (c >> 2), 6 + ((c >> 1) & 1), 6 + (c & 1))).collect();
        for (of_limit, expected) in [(0.99, (8, 8)), (1.01, (8, 0))] {
            let pu = |q: usize| -> Cons5 { [d, limit * (of_limit + 0.1 * ((q / (pnc * pnc)) as f64 - pc[0] as f64)), 0.0, 0.0, tau] };
            let child = |q: usize, how| prolong(&pu, pnc, pc, [q / (nc * nc), (q / nc) % nc, q % nc].map(|c| c % 2), how);
            for &q in &children {
                f.u[q] = child(q, Prolongation::Mc);
            }
            assert_eq!(f.fall_back(&children, &ParentCells { u: &pu, dye: None, nc: pnc, off }, None, |f, q| f.q[q][4]), expected);
            let p = pu((pc[0] * pnc + pc[1]) * pnc + pc[2]);
            let recovers = |q: usize| f.val_for(q, &f.u[q], 0.0).recovers(f.metric_at(q), &f.u[q], None, f.q[q][4]);
            if expected.1 == 8 {
                assert!(children.iter().all(|&q| f.u[q] == p && recovers(q)));
            } else {
                assert!(children.iter().all(|&q| f.u[q] == child(q, Prolongation::Minmod)) && children.iter().any(|&q| recovers(q)));
            }
        }
    }

    /// [`Valencia::recovers`] says yes exactly where the recovery itself works without a repair, with and without a
    /// field: states on both sides of the limit S² = τ(τ + 2D).
    #[test]
    fn recovers_agrees_with_the_recovery() {
        let eos = Eos::from(GammaLaw { gamma: 2.0 });
        let val = Valencia::new(&eos, 1e-12);
        let f = CellFluid::new(&flat(9, 0.5), [0.0; 3], FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-12), |_| [1e-3, 0.0, 0.0, 0.0, 1e-5]);
        let m = f.metric_at(0);
        let (mut yes, mut no) = (0, 0);
        for k in 0..4000u32 {
            // (low-discrepancy points: no random numbers needed)
            let r = |a: f64| (k as f64 * a).fract();
            let (d, v) = (1e-3 * 10f64.powf(-2.0 * r(0.754_877_666)), 0.5 * r(0.569_840_291));
            let w = 1.0 / (1.0 - v * v).sqrt();
            let (s, e) = (d * w * v, 0.02 * (r(0.437_016_024) - 0.5));
            let tau = d * (w - 1.0) + d * e;
            let guess = [d, 0.0, 0.0, 0.0, 1e-3 * d];
            let u = [d, 0.6 * s, 0.0, 0.8 * s, tau];
            let plain = matches!(val.to_prim_path(m, &u, &guess), Ok((_, None)));
            assert_eq!(val.recovers(m, &u, None, guess[4]), plain, "{u:?}");
            if tau > 0.0 {
                let b = [0.1 * d.sqrt() * r(0.31), 0.02 * d.sqrt(), 0.0];
                assert!(!val.recovers(m, &u, Some(&b), guess[4]) || val.to_prim_mhd(m, &u, &b, &guess).is_ok(), "{u:?} with B = {b:?}");
                assert_eq!(val.recovers(m, &u, Some(&[0.0; 3]), guess[4]), plain);
            }
            if plain { yes += 1 } else { no += 1 }
        }
        println!("{yes} states recovered, {no} not");
        assert!(yes > 1000 && no > 1000);
    }

    /// Bound matter of a nuclear table (ε < 0, so τ < 0 for cold matter at rest) keeps its state: primitives → conserved → primitives, with
    /// and without a field, for matter at rest and moving, cold and warm; no path acts, the prolongation's trial accepts it and |S| is
    /// not capped. A cell with less energy than any state of the table has becomes atmosphere, as with τ ≤ 0 for the other equations of state.
    #[test]
    fn bound_matter_of_a_table_keeps_its_state() {
        use crate::hydro::eos::tabulated::{bound, model::IdealModel, Table};
        use crate::hydro::fluid3d::Atmosphere;
        use crate::hydro::fluid_budget::Path;
        let model = IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 };
        let metric = CellFluid::new(&flat(9, 0.5), [0.0; 3], FluidOptions::new(GammaLaw { gamma: 2.0 }, 1e-12), |_| [1e-3, 0.0, 0.0, 0.0, 1e-5]);
        let m = metric.metric_at(0);
        for bind in [0.0, 0.0012, 0.009] {
            let t: &'static Table = Box::leak(Box::new(bound(model, [241, 41, 31], 1e-3, bind)));
            let eos = Eos::Tabulated(crate::hydro::eos::Tabulated::new(t, 1e-3, -1.0));
            let (mut negative, mut worst) = (0, 0.0f64);
            for rho in [1e-9, 1e-7, 1e-5, 8e-5, 1.28e-3] {
                for (temp, v) in [(0.0123f64, 0.0), (0.0123, 0.1), (0.7, 0.0), (0.7, 0.05), (9.0, 0.4)] {
                    let (y, ye) = (temp.ln(), 0.21);
                    let val = Atmosphere::default().valencia(&eos, 1e-12).with_state(ye, y, ye, y);
                    let q: Prim5 = [rho, 0.6 * v, 0.0, 0.8 * v, t.pressure_at(rho, y, ye)];
                    let u = val.to_cons(m, &q);
                    negative += (u[4] < 0.0) as usize;
                    let what = format!("eps lowered by {bind}, rho = {rho:e}, T = {temp}, v = {v}, tau/D = {:e}", u[4] / u[0]);
                    let (r, path) = val.to_prim_path(m, &u, &q).unwrap();
                    assert_eq!(path, None, "{what}");
                    assert!(val.recovers(m, &u, None, q[4]) && !val.momentum_capped(m, &u), "{what}");
                    // (the error of T, and so of p, is that of ε over its share that depends on T)
                    let off = |r: &Prim5| (r[0] / q[0] - 1.0).abs().max((r[4] / q[4] - 1.0).abs()).max((1..4).map(|i| (r[i] - q[i]).abs()).fold(0.0, f64::max));
                    worst = worst.max(off(&r));
                    let b = [0.02 * q[4].sqrt(), 0.1 * q[4].sqrt(), 0.0];
                    let ub = val.to_cons_mhd(m, &q, &b);
                    assert!(val.recovers(m, &ub, Some(&b), q[4]), "{what}, with a field");
                    let (r, _, _) = val.to_prim_mhd_t(m, &ub, &b, &q, None).unwrap();
                    worst = worst.max(off(&r));
                    assert!(off(&r) < 1e-6, "{what}, with a field: {r:?} for {q:?}");
                    // no state of the table has this little energy
                    let mut low = u;
                    low[4] = -(bind + 1e-6) * u[0] * 1.000001;
                    let (r, path) = val.to_prim_path(m, &low, &q).unwrap();
                    assert_eq!((r[0], path), (1e-12, Some(Path::TauNonPositive)), "{what}");
                    assert!(!val.recovers(m, &low, None, q[4]) && !val.recovers(m, &low, Some(&b), q[4]), "{what}");
                    assert_eq!(val.to_prim_mhd_t(m, &low, &b, &q, None).unwrap().0[0], 1e-12, "{what}");
                    // near the floor the density alone decides, as for every equation of state
                    let thin = u.map(|x| x * 1e-10 * (1e-9 / rho));
                    assert_eq!(val.to_prim_path(m, &thin, &q).unwrap().1, Some(Path::Floor), "{what}");
                }
            }
            println!("eps lowered by {bind}: {negative} of 25 states have tau < 0; largest error of rho, v, p {worst:.1e}");
            assert!(worst < 1e-6 && (negative > 0) == (bind > 0.0), "{worst:e}, {negative}");
        }
    }

    /// The run file that stopped with the MC default before the fall-back (the GPU test GF10's): a star moving at
    /// 0.15, its surface across the edge of the middle box. Its first recovery failed at t = 0 (S² = 1.16 τ(τ + 2D)).
    /// With the floor at 1e-12 it stopped after the fall-back too, as long as that ended with the parent's value.
    #[test]
    fn a_moving_star_across_a_box_edge_runs_with_the_default_prolongation() {
        let text = r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 0.5
points = 25
levels = 3
[initial_data]
kind = "tov"
k = 100.0
rho_c = 7.993e-3
radial_velocity = -0.15
[fluid.atmosphere]
rho_atm = 1e-10
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[gauge]
eta = 2.0
[evolution]
t_end = 0.5
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "fluid"
every = 0.25
"#;
        for floor in ["1e-10", "1e-12"] {
            let rf = crate::run::runfile::parse(&text.replace("rho_atm = 1e-10", &format!("rho_atm = {floor}"))).unwrap();
            assert_eq!(rf.evolution.prolongation, Prolongation::Mc, "the default");
            let dir = std::env::temp_dir().join(format!("nr_prolong_fallback_{floor}_{}", std::process::id()));
            crate::run::runner::run_with(&rf, "star", &dir, &[], &crate::run::runner::RunOptions::default(), |_| {}).unwrap();
            let o = crate::run::output::RunOutput::read(&dir.join("star.h5")).unwrap();
            let rows = &o.series("fluid").unwrap().rows;
            assert!(rows.len() >= 3 && rows.iter().flatten().all(|v| v.is_finite()));
            let _ = std::fs::remove_dir_all(&dir);
        }
    }

    /// The run's log says every tenth coarse step how many ghost cells fell back since the line before, and at the end how many
    /// in all: the intervals add up, and a run stopped between two lines and resumed logs the same lines. The output has nothing of it.
    #[test]
    fn the_log_counts_the_fall_back() {
        use crate::run::runner::{run_with, RunOptions};
        let text = r#"
format = 4
defaults = "0.16"
system = "fluid"
[grid]
spacing = 0.7
points = 17
levels = 3
[initial_data]
kind = "tov"
k = 100.0
rho_c = 7.993e-3
radial_velocity = -0.45
[fluid.atmosphere]
rho_atm = 1e-10
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[gauge]
eta = 2.0
[evolution]
courant = 0.1
t_end = 1.1
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "fluid"
every = 0.5
"#;
        let rf = crate::run::runfile::parse(text).unwrap();
        let base = std::env::temp_dir().join(format!("nr_fall_back_log_{}", std::process::id()));
        let run = |dir: &str, stop: Option<usize>, log: &mut Vec<String>| {
            run_with(&rf, "star", &base.join(dir), &[], &RunOptions { stop_after_steps: stop, checkpoint_minutes: Some(1e9), ..Default::default() }, |l| {
                if l.contains(": since t = ") || l.contains(": fall-back to t = ") {
                    log.push(l.to_string());
                }
            })
            .unwrap();
        };
        let (mut straight, mut resumed) = (Vec::new(), Vec::new());
        run("a", None, &mut straight);
        run("b", Some(12), &mut resumed);
        run("b", None, &mut resumed);
        println!("{}", straight.join("\n"));
        assert_eq!(straight, resumed);
        // (16 steps: a line at step 10, the rest, the total)
        let counts = |l: &str| -> [u64; 2] {
            let before = |what: &str| l.split(what).next().unwrap().rsplit([' ', '(']).next().unwrap().parse().unwrap();
            [before(" ghost cells fell back"), before(" to the parent's value")]
        };
        assert!(straight.len() == 3 && straight[2].contains(": fall-back to t = 1.1"));
        let n: Vec<[u64; 2]> = straight.iter().map(|l| counts(l)).collect();
        assert_eq!([n[0][0] + n[1][0], n[0][1] + n[1][1]], n[2]);
        assert!(n[0][0] > 0 && n[1][0] > 0 && n[2][0] >= n[2][1], "{n:?}");
        let o = crate::run::output::RunOutput::read(&base.join("a/star.h5")).unwrap();
        assert!(o.attrs().all(|(_, v)| !v.contains("fell back")) && o.series("fluid_interventions").unwrap().columns == crate::hydro::fluid_budget::columns());
        let _ = std::fs::remove_dir_all(&base);
    }
}
