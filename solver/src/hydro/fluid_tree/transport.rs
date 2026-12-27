//! The M1 neutrino transport ([`crate::hydro::m1`]) on the boxes of a [`FluidTree`].
//!
//! Each box, at the start of each of its steps (Berger–Oliger: a refined box twice per parent step), takes one step
//! of its radiation by the two-substep scheme of [`crate::hydro::m1::step`], operator split from the fluid as THC_M1 (the
//! fluid frozen during the radiation's step, then given what the radiation's sources exchanged). Its ghost cells:
//! on level 0 the outer boundary ([`crate::hydro::m1::outflow`]); on a refined box from the parent's radiation before and
//! after the parent's step, linear in time at the substep's time (the step's start, middle and end), then the
//! limited linear prolongation of the fluid ([`crate::hydro::fluid_cells::prolong_scalar`] per component) and the limits
//! N, E ≥ 0, |F| ≤ E. Restriction: the parent cells under a box's active cells take the mean of the eight children
//! (radiation and χ). Refluxing: the time integral of the face fluxes over a step (Δt times the second substep's
//! fluxes, which is what changes Uᵏ into Uᵏ⁺¹), summed over the child's two steps, corrects the parent cells next to
//! the child as the fluid's ([`FluidTree::reflux_into_parent`]). Without gravity the totals of the radiation and
//! the fluid together (energy τ + Σ E, momentum S_i + Σ F_i, lepton number D Y_e + N_νe − N_ν̄e) change only by
//! what crosses the outer boundary.

#![allow(clippy::neg_cmp_op_on_partial_ord)] // !(a > b) keeps NaN on the safe side

use super::{FluidTree, Parent};
use crate::hydro::eos::Eos;
use crate::hydro::fluid_cells::{prolong_scalar, CellFluid};
use crate::hydro::m1::{self, Coef, Frame, Moments, Rad, RadFaces, M1, NCOEF, NR, NS, NV};
use crate::mesh::step::BoxId;
pub(super) use crate::hydro::m1::Transport;

fn velocities(f: &CellFluid) -> Vec<[f64; 3]> {
    f.q.iter().map(|q| [q[1], q[2], q[3]]).collect()
}

fn cells<'a>(f: &'a CellFluid, vel: &'a [[f64; 3]]) -> m1::Cells<'a> {
    m1::Cells { dims: [f.nc; 3], h: f.h, ghost: f.ghost(), metric: &f.metric, vel }
}

impl FluidTree {
    /// Switch on the M1 transport ([`crate::hydro::m1`]; a tabulated EOS): every cell gets radiation, zero or in
    /// equilibrium with the matter ([`crate::hydro::m1::Initial`]), the coarse cells under finer boxes the mean of their
    /// children.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn enable_m1(&mut self, settings: M1) -> Result<(), String> {
        if !self.has_ye() {
            return Err("[neutrinos] m1 needs a tabulated equation of state ([fluid.eos] kind = \"tabulated\")".into());
        }
        if self.leakage.is_some() {
            return Err("[neutrinos]: leakage and m1 exclude each other".into());
        }
        let Eos::Tabulated(t) = &self.fluids[0][0].eos else { unreachable!() };
        let ye = (t.table.data[crate::hydro::eos::tabulated::H_Z0], t.table.data[crate::hydro::eos::tabulated::H_ZL]);
        let prm = settings.params(ye);
        for f in self.fluids.iter_mut().flatten() {
            let n = f.u.len();
            f.rad = vec![[0.0; NR]; n];
            f.chi = vec![[1.0 / 3.0; NS]; n];
            if settings.initial == m1::Initial::Equilibrium {
                let Eos::Tabulated(t) = &f.eos else { unreachable!() };
                for p in 0..n {
                    if f.q[p][0] > f.rho_atm_at(p) {
                        let comp = t.table.composition_at(f.q[p][0], f.temp[p], f.ye[p]);
                        let eq = m1::equilibrium(&prm, f.temp[p], &comp);
                        let m = &f.metric[p];
                        let fr = m1::frame(m, [f.q[p][1], f.q[p][2], f.q[p][3]]);
                        f.rad[p] = m1::equilibrium_state(&eq, &fr, m.sqrtg);
                    }
                }
            }
        }
        self.m1 = Some((settings, prm));
        for l in (1..self.fluids.len()).rev() {
            for c in 0..self.fluids[l].len() {
                self.restrict(l, c)?;
            }
        }
        Ok(())
    }

    /// The ghost cells of box (l, i)'s radiation `u` from its parent at parent-step fraction `s`.
    fn fill_rad_ghosts(fluid: &CellFluid, u: &mut [Rad], p: &Parent, s: f64) {
        let (w_old, w_new) = (1.0 - s, s);
        let nc = fluid.nc;
        for q in 0..u.len() {
            let c = [q / (nc * nc), (q / nc) % nc, q % nc];
            if (0..3).all(|a| fluid.active(c[a])) {
                continue;
            }
            let pc: [usize; 3] = std::array::from_fn(|a| p.off[a] + c[a] / 2);
            let side: [usize; 3] = std::array::from_fn(|a| c[a] % 2);
            let mut r: Rad = std::array::from_fn(|v| prolong_scalar(&|k: usize| w_old * p.rad_old[k][v] + w_new * p.rad_new[k][v], p.pnc, pc, side, fluid.prolongation));
            m1::limit_cell(&mut r, &fluid.metric[q].gi);
            u[q] = r;
        }
    }

    /// The ghost cells of a box's radiation `u`, from its parent at the fraction `at` of the parent's step, or by the outer boundary.
    pub(super) fn radiation_ghosts(&self, b: BoxId, parent: Option<&Parent>, u: &mut [Rad], at: f64) {
        let f = &self.fluids[b.level][b.index];
        match parent {
            Some(p) => Self::fill_rad_ghosts(f, u, p, at),
            None => m1::outflow(&cells(f, &velocities(f)), u),
        }
    }

    /// The first substep of the radiation's step of box `b` over `dt`.
    pub(super) fn first_substep(&self, b: BoxId, dt: f64) -> Result<Transport, String> {
        let (_, prm) = self.m1.as_ref().ok_or("there are no neutrinos to transport")?;
        let f = &self.fluids[b.level][b.index];
        let Eos::Tabulated(t) = &f.eos else { return Err("M1 needs a tabulated equation of state".into()) };
        let table = t.table;
        let coef = |p: usize, r: &Rad, mo: &[Moments; NS], _: &Frame| -> Coef {
            let rho = f.q[p][0];
            if !(rho > f.rho_atm_at(p)) {
                return [0.0; NCOEF];
            }
            let comp = table.composition_at(rho, f.temp[p], f.ye[p]);
            m1::coefficients(prm, rho, f.temp[p], f.ye[p], &comp, &m1::number_and_energy(r, mo, f.metric[p].sqrtg), dt, Some(table))
        };
        Ok(Transport::first(prm, &cells(f, &velocities(f)), &f.rad, &coef, dt))
    }

    /// The second substep, and what the radiation exchanged with the fluid.
    pub(super) fn second_substep(&mut self, b: BoxId, t: &mut Transport, dt: f64) -> Result<(), String> {
        let (_, prm) = self.m1.as_ref().ok_or("there are no neutrinos to transport")?;
        let f = &self.fluids[b.level][b.index];
        let fluid = |p: usize| [f.tau_fluid(p), f.u[p][0], f.dye[p]];
        let (rad, exchange) = t.second(prm, &cells(f, &velocities(f)), &f.rad, Some(&fluid), dt);
        let f = &mut self.fluids[b.level][b.index];
        f.rad = rad;
        for (p, ex) in exchange.iter().enumerate() {
            if ex.iter().all(|x| *x == 0.0) {
                continue;
            }
            f.u[p][4] += ex[0];
            for k in 0..3 {
                f.u[p][1 + k] += ex[1 + k];
            }
            f.dye[p] += ex[4];
        }
        Ok(())
    }

    /// The closure of box `b`'s new radiation, what left the grid and the counts; the time integral of the face fluxes over the step.
    pub(super) fn close_radiation(&mut self, b: BoxId, t: Transport) -> RadFaces {
        let f = &mut self.fluids[b.level][b.index];
        let chi = t.closure(&cells(f, &velocities(f)), &f.rad);
        f.chi = chi;
        self.m1_fallbacks += t.fallbacks;
        self.m1_failures += t.failures;
        if b.level == 0 {
            // what leaves through the outer boundary (the faces of the outermost active cells)
            let (nc, g, area) = (f.nc, f.ghost(), f.h * f.h);
            for a in 0..3 {
                for q in 0..f.u.len() {
                    let c = [q / (nc * nc), (q / nc) % nc, q % nc];
                    let sign = if c[a] == g {
                        -1.0
                    } else if c[a] == nc - g {
                        1.0
                    } else {
                        continue;
                    };
                    if !(0..3).all(|b| b == a || f.active(c[b])) {
                        continue;
                    }
                    let fx = &t.faces[a][q];
                    for s in 0..NS {
                        self.m1_left[0] += sign * area * fx[s * NV + 1];
                        for k in 0..3 {
                            self.m1_left[1 + k] += sign * area * fx[s * NV + 2 + k];
                        }
                    }
                    self.m1_left[4] += sign * area * (fx[0] - fx[NV]);
                }
            }
        }
        t.faces
    }

    /// Variable `v` of the radiation (species s: 5s = √γ N, 5s + 1 = √γ E, 5s + 2.. = √γ F_i) integrated over the
    /// composite grid without level 0's ghost layers (the outer boundary's copies; 0 without M1).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn radiation_total(&self, v: usize) -> f64 {
        if self.m1.is_none() {
            return 0.0;
        }
        self.composite_sum_at(|l, i, q, vol| {
            let f = &self.fluids[l][i];
            let nc = f.nc;
            if l == 0 && !(0..3).all(|a| f.active([q / (nc * nc), (q / nc) % nc, q % nc][a])) { 0.0 } else { f.rad[q][v] * vol }
        })
    }

    /// Energy, momentum and lepton number of fluid and radiation together over the composite grid: [τ + Σ E,
    /// S_x + Σ F_x, S_y + Σ F_y, S_z + Σ F_z, D Y_e + N_νe − N_ν̄e] (the quantities the coupling conserves; the
    /// radiation that left through the outer boundary is in [`FluidTree::m1_left`]).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn conserved_with_radiation(&self) -> [f64; 5] {
        let mut o = [self.total(4), self.total(1), self.total(2), self.total(3), self.total_ye()];
        if self.m1.is_some() {
            for s in 0..NS {
                o[0] += self.radiation_total(s * NV + 1);
                for k in 0..3 {
                    o[1 + k] += self.radiation_total(s * NV + 2 + k);
                }
            }
            o[4] += self.radiation_total(0) - self.radiation_total(NV);
        }
        o
    }

    /// The neutrinos leaving through the coordinate sphere of radius `r` about `centre` (M1): per species the
    /// luminosity ∮ √γ(αF^i − β^i E) n_i dA (erg/s) and the number rate ∮ α√γ n f^i n_i dA (1/s), from the cells
    /// containing the nodes of an `n_theta`-ring Gauss–Legendre quadrature on the finest box there: [L_νe, L_ν̄e,
    /// L_νx, Ṅ_νe, Ṅ_ν̄e, Ṅ_νx], ν_x the four heavy species together; zeros without M1. With `refresh` the cells'
    /// metric is first taken from the spacetime (a run evolved on the GPU).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn m1_luminosities(&mut self, centre: [f64; 3], r: f64, n_theta: usize, refresh: bool) -> [f64; 6] {
        if self.m1.is_none() {
            return [0.0; 6];
        }
        if refresh && !self.cowling {
            for (l, lv) in self.fluids.iter_mut().enumerate() {
                for (i, f) in lv.iter_mut().enumerate() {
                    f.refresh_metric(&self.tree.levels[l][i].grid);
                }
            }
        }
        self.m1_crossing(centre, r, n_theta)
    }

    /// [`FluidTree::m1_luminosities`] with the cells' metric as it is (the `neutrinos` observer: a run on the GPU
    /// refreshes it when the state is downloaded).
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn m1_crossing(&self, centre: [f64; 3], r: f64, n_theta: usize) -> [f64; 6] {
        let Some((settings, _)) = &self.m1 else { return [0.0; 6] };
        let eddington = settings.closure == m1::ClosureKind::Eddington;
        let sq = crate::analysis::sphere::SphereQuadrature::new(r, n_theta);
        let mut out = [0.0; 6];
        for node in &sq.nodes {
            let x: [f64; 3] = std::array::from_fn(|a| centre[a] + node.x[a]);
            let (l, i) = self.finest_at(x);
            let f = &self.fluids[l][i];
            let Some(q) = f.cell_at(x) else { continue };
            let m = &f.metric[q];
            let fr = m1::frame(m, [f.q[q][1], f.q[q][2], f.q[q][3]]);
            let u = &f.rad[q];
            let mo: [Moments; NS] = std::array::from_fn(|s| {
                let b = s * NV;
                m1::closure(u[b + 1] / m.sqrtg, &[u[b + 2] / m.sqrtg, u[b + 3] / m.sqrtg, u[b + 4] / m.sqrtg], &fr, m, eddington)
            });
            let nrm: [f64; 3] = std::array::from_fn(|a| node.x[a] / r);
            for a in 0..3 {
                let fl = m1::cell_flux(u, &mo, &fr, m, a);
                for s in 0..NS {
                    out[s] += node.weight * r * r * nrm[a] * fl[s * NV + 1];
                    out[3 + s] += node.weight * r * r * nrm[a] * fl[s * NV];
                }
            }
        }
        let l3 = crate::hydro::eos::LENGTH_UNIT_CGS.powi(3);
        let mass = crate::hydro::eos::DENSITY_UNIT_CGS * l3;
        let tu = crate::hydro::neutrinos::TIME_UNIT_CGS;
        let c2 = crate::hydro::eos::C_CGS * crate::hydro::eos::C_CGS;
        std::array::from_fn(|k| if k < 3 { out[k] * mass * c2 / tu } else { out[k] * mass / (crate::hydro::neutrinos::M_U_CGS * tu) })
    }
}

/// Rebuilt boxes (moved or merged): the radiation of a new cell from the parent (prolongation, then limits), χ = 1/3.
pub(super) fn prolong_radiation(pf: &CellFluid, f: &mut CellFluid, q: usize, pc: [usize; 3], side: [usize; 3]) {
    let mut r: Rad = std::array::from_fn(|v| prolong_scalar(&|k: usize| pf.rad[k][v], pf.nc, pc, side, f.prolongation));
    m1::limit_cell(&mut r, &f.metric[q].gi);
    f.rad[q] = r;
    f.chi[q] = [1.0 / 3.0; NS];
}
