//! A star's step on the processor: the list of [`crate::mesh::step::matter`] carried out on the boxes of a [`FluidTree`].

use super::transport::Transport;
use super::{accumulate, accumulate_rad, accumulate_ye, cell_offset, extrapolate_mag, zero_faces, zero_faces_ye, zero_rad_faces, FluidTree, Parent};
use crate::hydro::fluid3d::Cons5;
use crate::hydro::fluid_cells::{CellFluid, Faces, FacesYe, Prolongation};
use crate::hydro::m1::{Rad, RadFaces};
use crate::hydro::mhd::OuterPotential;
use crate::mesh::join::JoinOrder;
use crate::mesh::nested::RESTRICT_MARGIN;
use crate::mesh::refinement::Refined;
use crate::mesh::step::matter::{combine, flux_weight, mean, Matter, Neutrinos};
use crate::mesh::step::{BoxId, Op, Plan};

/// The values of a box: spacetime (none if it is fixed), conserved variables, magnetic state, D Y_e.
#[derive(Default)]
struct Values {
    z: Vec<f64>,
    u: Vec<Cons5>,
    m: Vec<f64>,
    y: Vec<f64>,
}

/// The time integral of the face fluxes over a step, for their correction.
#[derive(Default)]
pub(super) struct Sums {
    fluid: Option<Faces>,
    ye: Option<FacesYe>,
    radiation: Option<RadFaces>,
}

/// The rates of a stage and the fluxes they come from.
struct Rates {
    z: Vec<f64>,
    u: Vec<Cons5>,
    m: Vec<f64>,
    faces: Faces,
    y: Vec<f64>,
    faces_ye: FacesYe,
}

/// What is remembered of a box during a step.
#[derive(Default)]
struct Memory {
    start: Values,
    before: Values,
    after: Values,
    radiation_before: Vec<Rad>,
    radiation_after: Vec<Rad>,
    /// Over its own step, and over its parent's.
    own: Sums,
    over: Sums,
    /// The parent's spacetime one step earlier.
    earlier: Option<Vec<f64>>,
}

/// What is remembered of all boxes, and the work in hand.
pub(super) struct Step {
    memory: Vec<Vec<Memory>>,
    rates: Option<Rates>,
    transport: Option<Transport>,
}

impl FluidTree {
    /// The boxes and the physics that make the list of this star's step.
    fn facts(&self) -> (Vec<Vec<usize>>, Matter) {
        let neutrinos = match (&self.leakage, &self.m1) {
            (Some(_), _) => Neutrinos::Leakage,
            (_, Some(_)) => Neutrinos::Transport,
            _ => Neutrinos::None,
        };
        let metric_for_cells = self.fluids[0][0].prolongation == Prolongation::Mc;
        (self.tree.levels.iter().map(|l| l.iter().map(|b| b.parent).collect()).collect(), Matter { spacetime: !self.cowling, neutrinos, corrected: self.reflux, metric_for_cells })
    }

    /// The step of the coarsest box by `dt`.
    pub(super) fn step_by_list(&mut self, dt: f64) -> crate::Result<()> {
        let (parents, matter) = self.facts();
        let mut slot = self.plan.take();
        let plan = Plan::kept_matter(&mut slot, parents, matter);
        let done = self.carry_out_ops(plan, plan.ops(), dt);
        self.plan = slot;
        done
    }

    /// Only what the neutrinos do in a step of a star of one box.
    #[cfg(test)]
    pub(super) fn neutrinos_alone(&mut self, dt: f64) {
        let (parents, matter) = self.facts();
        let plan = Plan::of_matter(parents, matter);
        let end = plan.ops().iter().position(|o| matches!(o, Op::Begin { .. })).unwrap();
        self.carry_out_ops(&plan, &plan.ops()[..end], dt).unwrap();
    }

    pub(super) fn carry_out_ops(&mut self, plan: &Plan, ops: &[Op], dt: f64) -> crate::Result<()> {
        let mut step = Step { memory: self.fluids.iter().map(|l| l.iter().map(|_| Memory::default()).collect()).collect(), rates: None, transport: None };
        ops.iter().try_for_each(|op| {
            let b = op.of();
            self.carry_out(op, plan, dt * 0.5f64.powi(b.level as i32), &mut step).map_err(|e| crate::Error::in_box(b.level, b.index, e))
        })
    }

    /// Carry out one operation; `dt`: the box's own step.
    fn carry_out(&mut self, op: &Op, plan: &Plan, dt: f64, step: &mut Step) -> Result<(), String> {
        if self.radiation_only && matches!(op, Op::Cells { .. } | Op::Begin { .. } | Op::Rates { .. } | Op::Fluxes { .. } | Op::Combine { .. } | Op::Band { .. } | Op::Finish { .. } | Op::Edge { .. }) {
            return Ok(());
        }
        let b = op.of();
        let (l, i) = (b.level, b.index);
        let Step { memory, rates, transport } = step;
        match *op {
            // (the processor's arrays stay where they are)
            Op::Enter { .. } | Op::Leave { .. } => {}
            Op::Sums { .. } => memory[l][i].own = self.no_sums(b),
            Op::Metric { .. } => self.fluids[l][i].refresh_metric(&self.tree.levels[l][i].grid),
            Op::Depths { .. } => self.fill_tau_ghosts(l, i),
            Op::Leak { .. } => self.leak_box(l, i, dt),
            Op::HoldRadiation { .. } => memory[l][i].radiation_before = self.fluids[l][i].rad.clone(),
            Op::RadiationGhosts { substep, at, .. } => {
                if substep == 0 {
                    // the cells' field on the metric just taken: the field's part of τ, left out of the exchange's limit (review 4.5)
                    self.refresh_field(b);
                }
                let mut u = if substep == 1 { std::mem::take(&mut transport.as_mut().ok_or("no neutrinos are under way")?.star) } else { std::mem::take(&mut self.fluids[l][i].rad) };
                self.radiation_ghosts(b, self.parent_of(plan, b, memory).as_ref(), &mut u, at);
                *(if substep == 1 { &mut transport.as_mut().expect("as above").star } else { &mut self.fluids[l][i].rad }) = u;
            }
            Op::Radiation { substep: 0, .. } => *transport = Some(self.first_substep(b, dt)?),
            Op::Radiation { .. } => self.second_substep(b, transport.as_mut().ok_or("no neutrinos are under way")?, dt)?,
            Op::RadiationDone { .. } => {
                let faces = self.close_radiation(b, transport.take().ok_or("no neutrinos are under way")?);
                let m = &mut memory[l][i];
                accumulate_rad(&mut m.own.radiation, &faces);
                accumulate_rad(&mut m.over.radiation, &faces);
            }
            Op::Hold { .. } => memory[l][i].before = self.values(b),
            Op::Cells { at, .. } => {
                let p = self.parent_of(plan, b, memory).ok_or("the coarsest box has no parent")?;
                Self::fill_ghosts(&mut self.fluids[l][i], &p, at)?;
            }
            Op::Begin { .. } => {
                self.fluids[l][i].stage_dt = dt;
                memory[l][i].start = self.values(b);
            }
            Op::Rates { .. } => *rates = Some(self.rates(b)?),
            Op::Fluxes { stage, .. } => {
                let k = rates.as_ref().ok_or("the fluxes are missing")?;
                let weight = flux_weight(stage, dt);
                if l == 0 {
                    // the rest mass through level 0's outer faces (fluid_budget)
                    let f = &self.fluids[l][i];
                    let rows = crate::hydro::fluid_budget::boundary_rows(&k.faces, f.nc, f.ghost());
                    self.budget.outflow += crate::hydro::fluid_budget::stage_outflow(&rows, weight, f.h);
                }
                let m = &mut memory[l][i];
                for sums in [&mut m.own, &mut m.over] {
                    accumulate(&mut sums.fluid, &k.faces, weight);
                    accumulate_ye(&mut sums.ye, &k.faces_ye, weight);
                }
            }
            Op::Combine { stage, .. } => {
                let k = rates.take().ok_or("the rates are missing")?;
                let (x, w) = (&memory[l][i].start, mean(stage, dt));
                let f = &mut self.fluids[l][i];
                combine(f.u.as_flattened_mut(), w, x.u.as_flattened(), k.u.as_flattened());
                combine(&mut f.mag, w, &x.m, &k.m);
                combine(&mut f.dye, w, &x.y, &k.y);
                if !self.cowling {
                    combine(self.tree.levels[l][i].grid.raw_mut(), w, &x.z, &k.z);
                }
            }
            Op::Band { at, .. } => {
                let (up, down) = self.tree.levels.split_at_mut(l);
                let c = &mut down[0][i];
                let p = &up[l - 1][c.parent];
                let offset = std::array::from_fn(|a| c.origin[a] - p.origin[a]);
                let from = &memory[l - 1][c.parent];
                Refined::fill_band(&mut c.grid, p.grid.n(), p.grid.h(), offset, &from.before.z, &from.after.z, memory[l][i].earlier.as_deref(), at, JoinOrder::Four);
            }
            Op::Edge { .. } => {
                let f = &mut self.fluids[l][i];
                if let Some(outer) = f.mhd.map(|m| m.outer).filter(|&o| o != OuterPotential::Fixed) {
                    let (nc, g) = (f.nc, f.ghost());
                    extrapolate_mag(&mut f.mag, nc, g, outer == OuterPotential::Gradient);
                }
            }
            Op::Finish { .. } => self.tree.levels[l][i].grid.end_step(&self.params),
            Op::Recover { .. } => self.fluids[l][i].update_primitives()?,
            Op::Record { .. } => self.keep_in_ring(l, i, dt),
            Op::Keep { .. } => {
                memory[l][i].after = self.values(b);
                memory[l][i].radiation_after = self.fluids[l][i].rad.clone();
            }
            Op::Open { .. } => {
                let m = &mut memory[l][i];
                if self.reflux {
                    m.over = self.no_sums(b);
                }
                // (the tree has no earlier values while the box takes its steps)
                m.earlier = self.tree.older(l, i).map(|v| v.to_vec());
                self.tree.set_older(l, i, None);
            }
            Op::Hand { .. } => {
                let p = plan.parent(b);
                self.tree.set_older(l, i, Some(memory[p.level][p.index].before.z.clone()));
            }
            Op::Refill { .. } => unreachable!("the check refuses it in a star's list"),
            Op::Inject { .. } => {
                let offset = self.tree.cells_from_parent(l, i);
                let (up, down) = self.tree.levels.split_at_mut(l);
                let c = &down[0][i];
                Refined::restrict(&mut up[l - 1][c.parent].grid, &c.grid, offset, RESTRICT_MARGIN);
            }
            Op::Average { .. } => self.restrict(l, i)?,
            Op::Correct { .. } => {
                let p = plan.parent(b);
                let fine = std::mem::take(&mut memory[l][i].over);
                let coarse = &memory[p.level][p.index].own;
                if let (Some(fine), Some(own)) = (&fine.fluid, &coarse.fluid) {
                    self.reflux_into_parent(l, i, |a, q| fine[a][q], |a, q| own[a][q], |f, q, v, d| f.u[q][v] += d);
                }
                if let (Some(fine), Some(own)) = (&fine.ye, &coarse.ye) {
                    self.reflux_into_parent(l, i, |a, q| [fine[a][q]], |a, q| [own[a][q]], |f, q, _, d| f.dye[q] += d);
                }
                if let (Some(fine), Some(own)) = (&fine.radiation, &coarse.radiation) {
                    self.reflux_into_parent(l, i, |a, q| fine[a][q], |a, q| own[a][q], |f, q, v, d| f.rad[q][v] += d);
                }
            }
            Op::Close { .. } => {
                memory[l][i].over = Sums::default();
                memory[l][i].earlier = None;
            }
            Op::Release { .. } => {
                let over = std::mem::take(&mut memory[l][i].over);
                let earlier = memory[l][i].earlier.take();
                memory[l][i] = Memory { over, earlier, ..Memory::default() };
            }
        }
        Ok(())
    }

    fn values(&self, b: BoxId) -> Values {
        let f = &self.fluids[b.level][b.index];
        let z = if self.cowling { Vec::new() } else { self.tree.levels[b.level][b.index].grid.raw().to_vec() };
        Values { z, u: f.u.clone(), m: f.mag.clone(), y: f.dye.clone() }
    }

    fn no_sums(&self, b: BoxId) -> Sums {
        let n = self.fluids[b.level][b.index].u.len();
        Sums { fluid: Some(zero_faces(n)), ye: self.has_ye().then(|| zero_faces_ye(n)), radiation: self.m1.is_some().then(|| zero_rad_faces(n)) }
    }

    /// What `b` takes from its parent's cells (None: it is the coarsest box).
    fn parent_of<'a>(&self, plan: &Plan, b: BoxId, memory: &'a [Vec<Memory>]) -> Option<Parent<'a>> {
        let p = (b.level > 0).then(|| plan.parent(b))?;
        let from = &memory[p.level][p.index];
        let pf = &self.fluids[p.level][p.index];
        Some(Parent {
            u_old: &from.before.u,
            u_new: &from.after.u,
            m_old: &from.before.m,
            m_new: &from.after.m,
            dye_old: &from.before.y,
            dye_new: &from.after.y,
            rad_old: &from.radiation_before,
            rad_new: &from.radiation_after,
            pnc: pf.nc,
            off: cell_offset(pf, &self.fluids[b.level][b.index]),
        })
    }

    /// The stage rates of a box: the fluid's on its cells (with its face fluxes) and, unless Cowling, Z4c's
    /// with the fluid's stress-energy as the source (as [`crate::hydro::fluid3d::FluidZ4c`]).
    fn rates(&mut self, b: BoxId) -> Result<Rates, String> {
        let grid = &mut self.tree.levels[b.level][b.index].grid;
        let fluid = &mut self.fluids[b.level][b.index];
        let u = fluid.u.clone();
        let dye = fluid.dye.clone();
        let (ku, km, faces, ky, faces_ye) = if fluid.mhd.is_some() {
            let m = fluid.mag.clone();
            fluid.rhs_mhd(&u, &m, &dye)?
        } else {
            let (ku, ky, faces, faces_ye) = fluid.rhs_ye(&u, &dye)?;
            (ku, Vec::new(), faces, ky, faces_ye)
        };
        let kz = if self.cowling {
            Vec::new()
        } else {
            grid.set_source(Some(std::sync::Arc::new(fluid.stress_energy_points())));
            grid.rhs(&self.params, self.eps_ko)
        };
        Ok(Rates { z: kz, u: ku, m: km, faces, y: ky, faces_ye })
    }

    /// The cells' magnetic field from the magnetic state, on the cells' metric as it is.
    pub(super) fn refresh_field(&mut self, b: BoxId) {
        let f: &mut CellFluid = &mut self.fluids[b.level][b.index];
        if f.mhd.is_some() {
            f.refresh_fields();
        }
    }
}
