//! What a star in blocks takes on each card, worked out from the blocks alone: every array [`super::BlockedFluidTree`] allocates but
//! the failure ring's.

use super::super::layout::{BoxAt, Interpolation, Options};
use super::super::machine::Machine;
use super::super::{planner, room};
use super::super::memory::Traffic;
use super::super::route::{Copy, ROOMS};
use super::super::run::describe_blocks;
use super::parts::Part;
use super::plan::{cells, Halo, Shared, StarPlan};
use super::{COEFFICIENTS, DEPTHS, MOMENTS, RADIATION, SPECIES};
use super::{outer_faces, row_values, Room, FIELD, FLAGS, FLUID, RECOVERIES, STATES};
use crate::fluid::STRESS;
use crate::fluid_tree::{FDSZ, MSZ, VMSZ, VSZ};
use crate::BAND;
use roemer_core::hydro::fluid_cells::Coupling;
use roemer_core::hydro::{m1::NMP, neutrinos::NP};
use roemer_core::run::residency::FluidPhysics;
use roemer_core::spacetime::z4c::Z4C_FIELDS;

/// What a star's memory depends on, beside its boxes.
#[derive(Clone, Copy, Debug)]
pub(in super::super) struct Physics {
    /// Layers of ghost cells.
    pub ghost: usize,
    /// Values of the equation of state's table.
    pub table: Option<usize>,
    pub fixed: bool,
    /// There is a magnetic field; there are neutrinos with leakage, with the M1 transport.
    pub field: bool,
    pub leakage: bool,
    pub m1: bool,
    /// How the points and the cells are coupled.
    pub coupling: Coupling,
    pub reflux: bool,
    /// The outer boundary has fall-off weights.
    pub newrad: bool,
}

/// How a run is spread, before it is there.
pub(in super::super) struct Shares {
    /// The blocks in words ([`describe_blocks`]).
    pub blocks: String,
    /// Bytes on each card, and in the memory of each computer's processor.
    pub cards: Vec<u64>,
    pub processors: Vec<u64>,
}

/// The shares of `levels` on the cards of `m`: the first of [`Shared`] that fits, as [`super::BlockedFluidTree`]
/// takes them. A run needs no more: shares that follow the matter are taken only where they fit.
pub(in super::super) fn shares(levels: &[Vec<BoxAt>], run: Physics, options: &Options, m: &Machine) -> Result<Shares, String> {
    let (speeds, halo) = (m.speeds(), (Halo::of(run.ghost), run.coupling));
    let of = |how: Shared| {
        let plans: Vec<StarPlan> = levels.iter().map(|boxes| StarPlan::shared(boxes.clone(), halo, options, &speeds, how)).collect();
        bytes_of(&plans, levels, run, speeds.len()).map(|(blocks, cards)| (plans, blocks, cards))
    };
    let mut found = None;
    for how in Shared::ALL {
        let this = of(how)?;
        if planner::check_cards(&this.2, m).is_ok() {
            found = Some(this);
            break;
        }
    }
    let (plans, blocks, cards) = found.map_or_else(|| of(Shared::EqualBlocks), Ok)?;
    Ok(Shares { blocks, cards, processors: processor_bytes(&plans, levels, run, m) })
}

/// Bytes each computer's processor needs. The one with the run: the state with its time histories, and a block's on its way in two copies.
/// Each: the lists of what travels while they are made; with two computers the cable's buffers; the second also the table on its way.
fn processor_bytes(plans: &[StarPlan], levels: &[Vec<BoxAt>], run: Physics, m: &Machine) -> Vec<u64> {
    let physics = FluidPhysics { mhd: run.field, table: run.table.is_some(), leakage: run.leakage, m1: run.m1, ..Default::default() };
    let fluid: usize = levels.iter().flatten().flat_map(|b| physics.kept().into_iter().map(|k| k.values(b.n))).sum();
    let block = plans.iter().flat_map(|p| p.spots()).map(|s| s.stored.points()).max().unwrap_or(0);
    let state = room::tree_bytes(levels, Z4C_FIELDS) + 8 * (fluid + 2 * Z4C_FIELDS * block) as u64;
    let halo = plans.iter().map(|p| p.halo_points(false).len()).max().unwrap_or(0);
    let lists = (LISTED * halo) as u64;
    let mut all = planner::with_buffers(|| halo, m, state);
    all.iter_mut().for_each(|b| *b += lists);
    all.iter_mut().skip(1).for_each(|b| *b += 8 * run.table.unwrap_or(0) as u64);
    all
}

/// Bytes of a processor's memory for each halo point of a level while the lists of the level's exchanges are made. Measured for one level
/// (129³ and 145³): 210; a refined level has lists to and from its parents too.
const LISTED: usize = 400;

/// The blocks of `levels` in words, and the bytes on each of the cards, for these plans.
pub(super) fn bytes_of(plans: &[StarPlan], levels: &[Vec<BoxAt>], run: Physics, cards: usize) -> Result<(String, Vec<u64>), String> {
    let ye = |n: usize| if run.table.is_some() { n } else { 1 };
    let fourth_order = run.coupling == Coupling::FourthOrder;
    let field = |n: usize| if run.field { n } else { 1 };
    let depths = |n: usize| if run.leakage { DEPTHS * n } else { 1 };
    let radiation = |values: usize, n: usize| if run.m1 { values * n } else { 1 };
    let unless_fixed = |n: usize| if run.fixed { 1 } else { n };
    let fluid = |n: usize| FLUID * n + ye(n);
    // (the quantities that a child gives its parent: in cells, and through faces)
    let flowing = |n: usize| fluid(n) + radiation(RADIATION, n);
    let given = |n: usize| flowing(n) + depths(n) + radiation(SPECIES, n);
    // per card: values, and integers
    let (mut held, mut whole, mut lists) = (vec![0; cards], vec![0; cards], vec![0; cards]);
    let (mut room, mut mail, mut outer) = (vec![Room { points: 1, cells: 1, rows: 1, boxes: levels.iter().map(Vec::len).max().unwrap_or(1) }; cards], vec![1; cards], vec![0; cards]);
    for (l, plan) in plans.iter().enumerate() {
        let has_children = |bx: usize| levels.get(l + 1).is_some_and(|f| f.iter().any(|b| b.parent == bx));
        let mut rows = vec![0; cards];
        for s in plan.spots() {
            let (c, points, own) = (s.card, s.stored.points(), plan.own_cells(s));
            let n = cells(&s.stored).points();
            let registers = if run.reflux { has_children(s.bx) as usize + (l > 0) as usize } else { 0 };
            held[c] += Z4C_FIELDS * points + 2 * unless_fixed(Z4C_FIELDS * points) + (3 * FLUID + FLUID + MSZ) * n + 5 * ye(n) + registers * (3 * FLUID * n + ye(3 * n) + radiation(RADIATION, 3 * n));
            held[c] += 2 * depths(n) + 2 * radiation(RADIATION, n) + radiation(SPECIES, n) + radiation(COEFFICIENTS, n);
            held[c] += 3 * field(FIELD * points) + if run.field || fourth_order { VMSZ * points } else { 1 };
            held[c] += if l == 0 && run.newrad { s.own.points() } else { 1 };
            whole[c] += 2 * n;
            if l == 0 {
                outer[c] += outer_faces(plan.points.boxes[s.bx].n - 1, run.ghost).filter(|f| own.contains(f.2)).count();
            }
            rows[c] += row_values(&own);
            let r = &mut room[c];
            *r = Room { points: r.points.max(points), cells: r.cells.max(n), rows: r.rows.max(rows[c]), boxes: r.boxes };
        }
        let mut exchange = |routes: Vec<(Part, Vec<Copy>)>, from: &StarPlan, to: &StarPlan| {
            let mut slots = vec![0; cards];
            for (part, copies) in routes {
                let mut traffic = Traffic::new(cards);
                copies.iter().for_each(|x| traffic.0[from.spots()[x.from].card][to.spots()[x.to].card] += 1);
                for c in 0..cards {
                    slots[c] += traffic.slots(c) * part.values();
                    lists[c] += traffic.lists(c);
                }
            }
            mail.iter_mut().zip(slots).for_each(|(m, s)| *m = (*m).max(s));
        };
        // (what a table and an evolving spacetime add)
        let kept = |mut routes: Vec<(Part, Vec<Copy>)>| {
            routes.retain(|(p, _)| match p {
                Part::Electrons | Part::ElectronFaces => run.table.is_some(),
                Part::Fluid | Part::FluidFaces => true,
                Part::Depths => run.leakage,
                Part::Radiation | Part::RadiationFaces | Part::Chi => run.m1,
                p if p.of_field() => run.field,
                _ => !run.fixed,
            });
            routes
        };
        let (halo, near, far, corners) = (plan.halo_cells(), plan.halo_points(false), plan.halo_points(true), plan.far_corners());
        let mut routes = vec![(Part::Fluid, halo.clone()), (Part::Electrons, halo), (Part::Spacetime, near), (Part::Metric, far.clone()), (Part::Lapse, far.clone()), (Part::Field, plan.halo_points(false)), (Part::Potential, corners), (Part::Depths, plan.halo_cells_within(1)), (Part::Radiation, plan.halo_cells_within(2))];
        if fourth_order {
            routes.insert(5, (Part::Shift, far));
        }
        exchange(kept(routes), plan, plan);
        let Some(up) = l.checked_sub(1).map(|u| &plans[u]) else { continue };
        let offs: Vec<[usize; 3]> = plan.points.boxes.iter().map(|b| offset(&up.points.boxes[b.parent], b)).collect();
        let (mut of_cells, mut of_points, mut of_field) = (Vec::new(), Vec::new(), Vec::new());
        for (b, s) in plan.spots().iter().enumerate() {
            let bx = &plan.points.boxes[s.bx];
            if let Some(from) = plan.ghosts(s, offs[s.bx], run.ghost) {
                of_cells.extend(from.needed.iter().map(|&i| up.copy_cell(bx.parent, i, b, from.patch.index(i))));
                held[s.card] += 2 * fluid(from.patch.points()) + 2 * radiation(RADIATION, from.patch.points()) + depths(from.patch.points());
            }
            if let Some(from) = plan.field_ghosts(s, offs[s.bx], run.ghost, up.points.boxes[bx.parent].n).filter(|_| run.field) {
                of_field.extend(from.needed.iter().map(|&i| up.points.copy(bx.parent, i, b, from.patch.index(i))));
                held[s.card] += 2 * FIELD * from.patch.points();
            }
            if run.fixed || (0..3).all(|a| s.own.lo[a] >= BAND && s.own.hi[a] + BAND <= bx.n) {
                continue;
            }
            let interior = bx.interior();
            if let Some(ip) = Interpolation::new(&plan.points, &up.points, s, false, |i| !interior.contains(i))? {
                of_points.extend(ip.copies(&up.points, bx.parent, b));
                held[s.card] += ip.weights.len() + 3 * Z4C_FIELDS * ip.patch.points();
                whole[s.card] += ip.at.len() + ip.base.len();
            }
        }
        exchange(kept(vec![(Part::Fluid, of_cells.clone()), (Part::Electrons, of_cells.clone()), (Part::Spacetime, of_points), (Part::Field, of_field), (Part::Radiation, of_cells.clone()), (Part::Depths, of_cells)]), up, plan);
        let found = plan.upward(up, &offs, run.ghost)?;
        for ((s, children), fine) in plan.spots().iter().zip(&found.children).zip(&found.fine) {
            let fine = if run.reflux { fine.len() } else { 0 };
            for (n, values) in [(children.len(), given(children.len())), (fine, flowing(fine))].into_iter().filter(|(n, _)| *n > 0) {
                held[s.card] += values;
                whole[s.card] += n;
            }
        }
        for (s, corrected) in up.spots().iter().zip(&found.cell).filter(|(_, c)| run.reflux && !c.is_empty()) {
            held[s.card] += flowing(corrected.len());
            whole[s.card] += 2 * corrected.len();
        }
        let mut routes = vec![(Part::Fluid, found.means.clone()), (Part::Electrons, found.means.clone()), (Part::Radiation, found.means.clone()), (Part::Chi, found.means.clone()), (Part::Depths, found.means)];
        if !run.fixed {
            routes.push((Part::Spacetime, plan.points.restriction(&up.points)));
        }
        for (k, (places, copies)) in plan.field_upward(up, &offs, run.ghost).into_iter().enumerate().filter(|_| run.field) {
            for (s, at) in plan.spots().iter().zip(places) {
                held[s.card] += at.len();
                whole[s.card] += at.len();
            }
            routes.push((Part::Entry(k), copies));
        }
        if run.reflux {
            routes.extend([(Part::FluidFaces, found.sums.clone()), (Part::ElectronFaces, found.sums.clone()), (Part::RadiationFaces, found.sums)]);
        }
        exchange(kept(routes), plan, up);
    }
    let total = |c: usize| {
        let (r, n) = (&room[c], room[c].cells);
        let of_field = if run.field { (3 + 1 + FIELD) * r.points + (3 + 3 * FDSZ) * n + 3 } else { 0 };
        let of_neutrinos = if run.leakage || run.m1 { depths(n) + radiation(MOMENTS, n) + radiation(3 * RADIATION, n) + radiation(RADIATION, n) + radiation(RADIATION, outer[c]).max(1) + if run.m1 { NMP } else { NP } + 1 } else { 0 };
        let shared = of_neutrinos + of_field + VSZ * r.points + unless_fixed(STRESS * r.points) + (3 * FLUID + FLUID + STRESS + 1) * n + ye(3 * n) + ye(n) + 17 + r.rows + (STATES * outer[c]).max(1);
        let integers = whole[c] + 2 * outer[c] + n + FLAGS * RECOVERIES * r.boxes;
        // (the mail has one room that is used, and one value in each of the others)
        (8 * (held[c] + shared + mail[c] + ROOMS.len() - 1 + run.table.unwrap_or(0)) + 4 * integers + lists[c]) as u64
    };
    Ok((describe_blocks(plans.iter().map(|p| p.spots()), cards), (0..cards).map(total).collect()))
}

/// [`roemer_core::hydro::fluid_tree::cell_offset`] of box `b` in its parent `p`.
pub(super) fn offset(p: &BoxAt, b: &BoxAt) -> [usize; 3] {
    crate::refine_tree::restrict_offset(p.n, p.h, p.origin, b.n, b.origin).map(|v| v as usize)
}
