//! The step of a star as a list: the Runge–Kutta scheme of order 3 with three stages, its order, and what [`Plan::check`] knows of it.
//!
//! A stage's new values are a mean of those before the step, those of the stage, and its rates ([`mean`]; Shu & Osher 1988, J. Comput. Phys. 77, 439).
//! Over the whole step the stages' fluxes count with [`flux_weight`]. The order of a box's step, and what of it a run needs, is written in
//! `Plan::matter_step`; the operations are explained at [`Op`].

use super::{BoxId, Op, Plan};

/// Stages of a step.
pub const STAGES: usize = 3;
/// Substeps of the neutrinos' transport in a step.
pub const SUBSTEPS: usize = 2;
/// Where the stages lie in the step (the last entry: the new values).
pub const NODES: [f64; STAGES + 1] = [0.0, 1.0, 0.5, 1.0];

/// The next values after `stage` are a · (those before the step) + b · (those of the stage) + c · (its rates), in a step of `dt`: (a, b, c).
pub fn mean(stage: usize, dt: f64) -> (f64, f64, f64) {
    [(1.0, 0.0, dt), (0.75, 0.25, 0.25 * dt), (1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0 * dt)][stage]
}

/// v ← a·x + b·v + c·k.
pub(crate) fn combine(v: &mut [f64], (a, b, c): (f64, f64, f64), x: &[f64], k: &[f64]) {
    v.iter_mut().zip(x).zip(k).for_each(|((v, x), k)| *v = a * x + b * *v + c * k);
}

/// What the fluxes of `stage` count over a step of `dt`.
pub fn flux_weight(stage: usize, dt: f64) -> f64 {
    [dt / 6.0, dt / 6.0, 2.0 / 3.0 * dt][stage]
}

/// How neutrinos are treated.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Neutrinos {
    #[default]
    None,
    /// They carry energy away at once.
    Leakage,
    /// Their energy and momentum densities are evolved.
    Transport,
}

/// What of a star's step a run needs.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Matter {
    /// The spacetime evolves too.
    pub spacetime: bool,
    pub neutrinos: Neutrinos,
    /// The fluxes at the faces of refined boxes are corrected.
    pub corrected: bool,
    /// Filling the ghost cells of a refined box needs the cells' metric.
    pub metric_for_cells: bool,
}

impl Plan {
    /// One step of `b` and all that lies in it; `half`: the first or the second half of the parent's step.
    pub(super) fn matter_step(&mut self, m: Matter, b: BoxId, half: Option<usize>) {
        let children = self.children(b);
        let parent = !children.is_empty();
        let at = |fraction: f64| half.map_or(fraction, |half| 0.5 * half as f64 + 0.5 * fraction);
        let cells_need_metric = m.spacetime && m.metric_for_cells && half.is_some();
        let ops = &mut self.ops;
        ops.push(Op::Enter { b });
        if m.corrected && parent {
            ops.push(Op::Sums { b });
        }
        // (the neutrinos leave the spacetime as it is: the metric they take serves the first stage too)
        let mut metric = m.spacetime && m.neutrinos != Neutrinos::None;
        if metric {
            ops.push(Op::Metric { b });
        }
        match m.neutrinos {
            Neutrinos::None => {}
            Neutrinos::Leakage => {
                if half.is_some() {
                    ops.push(Op::Depths { b });
                }
                ops.push(Op::Leak { b });
            }
            Neutrinos::Transport => {
                if parent {
                    ops.push(Op::HoldRadiation { b });
                }
                for substep in 0..SUBSTEPS {
                    ops.extend([Op::RadiationGhosts { b, substep, at: at(0.5 * substep as f64) }, Op::Radiation { b, substep }]);
                }
                ops.extend([Op::RadiationGhosts { b, substep: SUBSTEPS, at: at(1.0) }, Op::RadiationDone { b }]);
            }
        }
        if parent {
            ops.push(Op::Hold { b });
        }
        if half.is_some() {
            if cells_need_metric && !metric {
                ops.push(Op::Metric { b });
                metric = true;
            }
            ops.push(Op::Cells { b, at: at(0.0) });
        }
        ops.push(Op::Begin { b });
        for stage in 0..STAGES {
            if m.spacetime && !metric {
                ops.push(Op::Metric { b });
            }
            ops.push(Op::Rates { b, stage });
            if m.corrected || half.is_none() {
                ops.push(Op::Fluxes { b, stage });
            }
            ops.push(Op::Combine { b, stage });
            let node = at(NODES[stage + 1]);
            if m.spacetime && half.is_some() {
                ops.push(Op::Band { b, at: node });
            }
            if m.spacetime && stage + 1 == STAGES {
                ops.push(Op::Finish { b });
            }
            if cells_need_metric {
                ops.push(Op::Metric { b });
            }
            metric = cells_need_metric;
            ops.push(if half.is_some() { Op::Cells { b, at: node } } else { Op::Edge { b, at: node } });
        }
        if m.spacetime && !metric {
            ops.push(Op::Metric { b });
        }
        ops.push(Op::Recover { b });
        if b.level + 1 == self.parents.len() {
            ops.push(Op::Record { b });
        }
        if parent {
            ops.push(Op::Keep { b });
        }
        ops.push(Op::Leave { b });
        for c in children {
            self.ops.push(Op::Open { b: c });
            self.matter_step(m, c, Some(0));
            self.matter_step(m, c, Some(1));
            if m.spacetime {
                self.ops.extend([Op::Hand { b: c }, Op::Inject { b: c }]);
            }
            self.ops.push(Op::Average { b: c });
            if m.corrected {
                self.ops.push(Op::Correct { b: c });
            }
            self.ops.push(Op::Close { b: c });
        }
        if parent {
            self.ops.push(Op::Recover { b });
        }
        self.ops.push(Op::Release { b });
    }

    /// [`Plan::check`] for a star.
    pub(super) fn check_matter(&self, m: Matter) -> Result<(), String> {
        let mut books = Books::new(self, m);
        for (n, op) in self.ops.iter().enumerate() {
            books.enter(op).map_err(|e| format!("operation {n}, {op:?}: {e}"))?;
        }
        let end = books.length(0);
        for (l, boxes) in books.boxes.iter().enumerate() {
            if let Some(i) = boxes.iter().position(|a| a.at != Place::Waiting || a.time != end || !a.primitives) {
                return Err(format!("box {i} of level {l} is not at the end of the step, or its primitives are not"));
            }
        }
        Ok(())
    }
}

/// Where a box is in the list.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
enum Place {
    /// Between two of its steps.
    #[default]
    Waiting,
    /// In its own step.
    Stepping,
    /// Its own step is done, its children take theirs.
    Children,
}

/// How far a child is, seen from its parent.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct Child {
    /// Its two steps have begun.
    open: bool,
    handed: bool,
    injected: bool,
    averaged: bool,
    corrected: bool,
    closed: bool,
}

/// How many stages and how many steps of the neutrinos a sum of fluxes holds.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct Sum {
    stages: usize,
    radiation: usize,
}

/// What is known of a box.
#[derive(Clone, Copy, Debug, Default)]
struct Account {
    at: Place,
    /// The time of its values and of the start of its step, and the stage the values belong to.
    time: i64,
    start: i64,
    stage: usize,
    begun: bool,
    /// The spacetime's band and the ghost cells of these values are filled, the last stage's spacetime finished.
    band: bool,
    cells: bool,
    finished: bool,
    /// The cells' metric is that of the spacetime now; the primitives belong to the values.
    metric: bool,
    primitives: bool,
    /// This stage's rates have been computed, its fluxes added.
    rates: bool,
    fluxes: bool,
    recorded: bool,
    /// The neutrinos: the substep (after the last one: closed), their ghosts, the optical depths of the ghost cells.
    substep: usize,
    radiation_ghosts: bool,
    depths: bool,
    neutrinos: bool,
    /// Kept for the children: the neutrinos and the values before the step, all after it.
    held_radiation: bool,
    held: bool,
    kept: bool,
    /// The sums of the fluxes over its own step and over its parent's.
    own: Option<Sum>,
    over: Option<Sum>,
    /// The time of the parent's earlier spacetime.
    earlier: i64,
    child: Child,
}

/// Whose work lies in the arrays that all boxes share: the rates and fluxes of a stage, or the neutrinos of a substep.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Room {
    Stage(BoxId, usize),
    Radiation(BoxId, usize),
}

struct Books<'a> {
    plan: &'a Plan,
    m: Matter,
    boxes: Vec<Vec<Account>>,
    room: Option<Room>,
}

fn need(ok: bool, what: &'static str) -> Result<(), &'static str> {
    if ok { Ok(()) } else { Err(what) }
}

impl<'a> Books<'a> {
    fn new(plan: &'a Plan, m: Matter) -> Self {
        let mut books = Self { plan, m, boxes: Vec::new(), room: None };
        let first = |l: usize| Account { primitives: true, earlier: if l > 0 { -books.length(l - 1) } else { 0 }, ..Account::default() };
        books.boxes = plan.parents.iter().enumerate().map(|(l, boxes)| vec![first(l); boxes.len()]).collect();
        books
    }

    /// A step of a level in whole numbers: the finest box's is 2.
    fn length(&self, level: usize) -> i64 {
        1 << (self.plan.parents.len() - level)
    }

    /// The parent of `b`, if it waits for its children.
    fn waiting_parent(&self, b: BoxId) -> Result<Account, &'static str> {
        let p = (b.level > 0).then(|| self.plan.parent(b)).ok_or("the coarsest box has no parent")?;
        let p = self.boxes[p.level][p.index];
        need(p.at == Place::Children, "the parent has not done its own step")?;
        Ok(p)
    }

    /// The parent's children before `b` are closed, those after it not yet open.
    fn in_turn(&self, b: BoxId) -> Result<(), &'static str> {
        let siblings = self.plan.children(self.plan.parent(b));
        let right = siblings.iter().all(|s| {
            let c = self.boxes[s.level][s.index].child;
            s.index == b.index || if s.index < b.index { c.closed } else { !c.open && !c.closed }
        });
        need(right, "the children of a box do not take turns")
    }

    /// Whether what is taken at the fraction `at` of the parent's step (of the coarsest box's own step) is for the time `time` of `b`.
    fn timely(&self, b: BoxId, a: &Account, at: f64, time: f64) -> Result<(), &'static str> {
        let (from, length) = if b.level > 0 { (self.waiting_parent(b)?.start, self.length(b.level - 1)) } else { (a.start, self.length(0)) };
        need(from as f64 + at * length as f64 == time, "this is for another time")
    }

    /// `c` has taken both steps of its turn.
    fn caught_up(&self, c: &Account, parent: &Account) -> Result<(), &'static str> {
        need(c.child.open && c.at == Place::Waiting && c.time == parent.time, "the box has not caught up with its parent")
    }

    /// Enter one operation in the books.
    fn enter(&mut self, op: &Op) -> Result<(), &'static str> {
        let b = op.of();
        need(self.boxes.get(b.level).is_some_and(|l| b.index < l.len()), "there is no such box")?;
        let m = self.m;
        let mut a = self.boxes[b.level][b.index];
        let children = self.plan.children(b);
        let (parent, coarsest) = (!children.is_empty(), b.level == 0);
        let stepping = need(a.at == Place::Stepping, "the box is not in its own step");
        let dt = self.length(b.level) as f64;
        let metric = need(a.metric || !m.spacetime, "the cells' metric is not that of the spacetime");
        match *op {
            Op::Enter { .. } => {
                need(a.at == Place::Waiting && a.primitives, "the box is in a step, or its primitives are not those of its values")?;
                if coarsest {
                    need(a.time == 0, "the step is done")?;
                } else {
                    need(a.child.open && a.time < self.waiting_parent(b)?.time, "it is not this box's turn, or it has caught up")?;
                }
                a = Account { at: Place::Stepping, time: a.time, start: a.time, primitives: true, over: a.over, earlier: a.earlier, child: a.child, neutrinos: m.neutrinos == Neutrinos::None, ..Account::default() };
            }
            Op::Sums { .. } => {
                stepping?;
                need(m.corrected && parent && a.own.is_none() && !a.begun && a.substep == 0, "these sums are not wanted, or it is too late for them")?;
                a.own = Some(Sum::default());
            }
            Op::Metric { .. } => {
                stepping?;
                need(m.spacetime && !a.metric, "the metric is known")?;
                need(a.stage == 0 || (a.band || coarsest) && (a.stage < STAGES || a.finished), "the spacetime of this stage is not complete")?;
                a.metric = true;
            }
            Op::Depths { .. } => {
                stepping?;
                need(m.neutrinos == Neutrinos::Leakage && !a.depths && !a.neutrinos, "no depths are wanted")?;
                self.waiting_parent(b)?;
                a.depths = true;
            }
            Op::Leak { .. } => {
                stepping?;
                metric?;
                need(m.neutrinos == Neutrinos::Leakage && !a.neutrinos && a.primitives && !a.held && !a.cells, "it is not the time of the leakage")?;
                need(a.depths || coarsest, "the ghost cells have no optical depths")?;
                a.neutrinos = true;
            }
            Op::HoldRadiation { .. } => {
                stepping?;
                need(m.neutrinos == Neutrinos::Transport && parent && !a.held_radiation && a.substep == 0 && !a.radiation_ghosts, "the neutrinos are not those before the step")?;
                a.held_radiation = true;
            }
            Op::RadiationGhosts { substep, at, .. } => {
                stepping?;
                metric?;
                need(m.neutrinos == Neutrinos::Transport && !a.neutrinos && a.substep == substep && !a.radiation_ghosts, "these ghost cells are not wanted")?;
                need(a.held_radiation || !parent, "the neutrinos before the step have not been kept")?;
                need(substep == 0 || self.room == Some(Room::Radiation(b, substep - 1)), "another box has used the neutrinos' arrays")?;
                self.timely(b, &a, at, a.start as f64 + substep as f64 / SUBSTEPS as f64 * dt)?;
                a.radiation_ghosts = true;
            }
            Op::Radiation { substep, .. } => {
                stepping?;
                need(a.radiation_ghosts && a.substep == substep && substep < SUBSTEPS, "the neutrinos of this substep are not ready")?;
                need(substep == 0 || self.room == Some(Room::Radiation(b, substep - 1)), "another box has used the neutrinos' arrays")?;
                need(a.primitives && !a.held && !a.cells, "it is not the time of the neutrinos")?;
                need(a.own.is_some() || !(m.corrected && parent), "the sums of the fluxes have not been started")?;
                (a.substep, a.radiation_ghosts) = (substep + 1, false);
                self.room = Some(Room::Radiation(b, substep));
            }
            Op::RadiationDone { .. } => {
                stepping?;
                need(a.substep == SUBSTEPS && a.radiation_ghosts && !a.neutrinos, "the neutrinos' step is not done")?;
                need(self.room == Some(Room::Radiation(b, SUBSTEPS - 1)), "another box has used the neutrinos' arrays")?;
                for sum in [&mut a.own, &mut a.over].into_iter().flatten() {
                    sum.radiation += 1;
                }
                a.neutrinos = true;
            }
            Op::Hold { .. } => {
                stepping?;
                need(parent && a.neutrinos && !a.held && !a.cells && !a.begun, "the values are not those before the step")?;
                a.held = true;
            }
            Op::Cells { at, .. } => {
                stepping?;
                need(!a.cells && a.begun != (a.stage == 0), "the ghost cells do not wait for values")?;
                need(a.neutrinos && (a.held || !parent), "it is too early for the ghost cells")?;
                need(a.stage == 0 || !m.spacetime || a.band && (a.stage < STAGES || a.finished), "the spacetime of this stage is not complete")?;
                if m.metric_for_cells {
                    metric?;
                }
                self.waiting_parent(b)?;
                self.timely(b, &a, at, a.time as f64)?;
                a.cells = true;
            }
            Op::Begin { .. } => {
                stepping?;
                need(!a.begun && a.neutrinos && (a.held || !parent) && (a.cells || coarsest), "the values are not ready for the stages")?;
                a.begun = true;
            }
            Op::Rates { stage, .. } => {
                stepping?;
                metric?;
                need(a.begun && a.stage == stage && stage < STAGES && !a.rates, "the box does not hold this stage's values, or their rates are known")?;
                need(a.cells || coarsest && stage == 0, "the ghost cells of these values are not filled")?;
                need(a.own.is_some() || !(m.corrected && parent), "the sums of the fluxes have not been started")?;
                // (the primitives are now those of the stage)
                (a.rates, a.primitives) = (true, false);
                self.room = Some(Room::Stage(b, stage));
            }
            Op::Fluxes { stage, .. } => {
                need((m.corrected || coarsest) && !a.fluxes, "these fluxes are not wanted, or have been added")?;
                need(self.room == Some(Room::Stage(b, stage)), "the fluxes are those of another box or stage")?;
                for sum in [&mut a.own, &mut a.over].into_iter().flatten() {
                    sum.stages += 1;
                }
                a.fluxes = true;
            }
            Op::Combine { stage, .. } => {
                need(self.room == Some(Room::Stage(b, stage)), "the rates are those of another box or stage")?;
                need(a.fluxes || !(m.corrected || coarsest), "the fluxes of the stage have not been added")?;
                (a.rates, a.fluxes, a.band, a.cells, a.metric) = (false, false, false, false, false);
                a.stage = stage + 1;
                a.time = a.start + (NODES[stage + 1] * dt) as i64;
                self.room = None;
            }
            Op::Band { at, .. } => {
                stepping?;
                need(m.spacetime && a.stage > 0 && !a.band, "the band does not wait for values")?;
                need(a.earlier == self.waiting_parent(b)?.start - self.length(b.level - 1), "the parent's earlier values are not those of one step before")?;
                self.timely(b, &a, at, a.time as f64)?;
                a.band = true;
            }
            Op::Edge { at, .. } => {
                stepping?;
                need(coarsest && a.stage > 0 && !a.cells, "the edge does not wait for values")?;
                need(!m.spacetime || a.stage < STAGES || a.finished, "the spacetime of this stage is not complete")?;
                self.timely(b, &a, at, a.time as f64)?;
                a.cells = true;
            }
            Op::Finish { .. } => {
                stepping?;
                need(m.spacetime && a.stage == STAGES && !a.finished && (a.band || coarsest), "the new spacetime is not ready")?;
                a.finished = true;
            }
            Op::Recover { .. } => {
                need(!a.primitives, "the primitives are those of the values")?;
                if a.at == Place::Children {
                    need(children.iter().all(|c| self.boxes[c.level][c.index].child.closed), "the children have not caught up")?;
                } else {
                    stepping?;
                    metric?;
                    need(a.stage == STAGES && a.cells, "the new values are not complete")?;
                }
                a.primitives = true;
            }
            Op::Record { .. } => {
                stepping?;
                need(b.level + 1 == self.boxes.len() && a.stage == STAGES && a.primitives && !a.recorded, "there is nothing to record")?;
                a.recorded = true;
            }
            Op::Keep { .. } => {
                stepping?;
                need(parent && a.stage == STAGES && a.primitives && !a.kept, "the values are not those after the step")?;
                a.kept = true;
            }
            Op::Leave { .. } => {
                stepping?;
                need(a.stage == STAGES && a.primitives && (a.kept || !parent), "the box's own step is not done")?;
                need(a.recorded || b.level + 1 < self.boxes.len(), "the step has not been recorded")?;
                a.at = Place::Children;
            }
            Op::Open { .. } => {
                self.in_turn(b)?;
                let p = self.waiting_parent(b)?;
                need(!a.child.open && !a.child.closed && a.at == Place::Waiting && a.time == p.start, "the box has had its turn")?;
                a.child.open = true;
                a.over = m.corrected.then(Sum::default);
            }
            Op::Hand { .. } => {
                let p = self.waiting_parent(b)?;
                self.caught_up(&a, &p)?;
                need(m.spacetime && !a.child.handed, "the box has these values")?;
                (a.earlier, a.child.handed) = (p.start, true);
            }
            Op::Refill { .. } => return Err("a star's boxes fill their edges once"),
            Op::Inject { .. } => {
                let p = self.waiting_parent(b)?;
                self.caught_up(&a, &p)?;
                need(m.spacetime && !a.child.injected, "the box has been copied")?;
                a.child.injected = true;
            }
            Op::Average { .. } => {
                let p = self.waiting_parent(b)?;
                self.caught_up(&a, &p)?;
                need(!a.child.averaged, "the box has been averaged")?;
                a.child.averaged = true;
                self.changed(b);
            }
            Op::Correct { .. } => {
                let p = self.waiting_parent(b)?;
                self.caught_up(&a, &p)?;
                need(m.corrected && a.child.averaged && !a.child.corrected, "the averages come before the correction, and it comes once")?;
                let full = |steps: usize| Some(Sum { stages: steps * STAGES, radiation: if m.neutrinos == Neutrinos::Transport { steps } else { 0 } });
                need(p.own == full(1) && a.over == full(2), "a sum of the fluxes is not complete")?;
                a.child.corrected = true;
            }
            Op::Close { .. } => {
                let c = a.child;
                need(c.open && c.averaged && (c.corrected || !m.corrected) && (c.handed && c.injected || !m.spacetime), "the parent has not taken all from the box")?;
                a.child = Child { closed: true, ..Child::default() };
                a.over = None;
            }
            Op::Release { .. } => {
                need(a.at == Place::Children && a.primitives, "the box has not finished its step")?;
                for c in children {
                    let c = &mut self.boxes[c.level][c.index].child;
                    need(std::mem::take(c).closed, "a child has not finished")?;
                }
                a = Account { time: a.time, primitives: true, over: a.over, earlier: a.earlier, child: a.child, ..Account::default() };
            }
        }
        self.boxes[b.level][b.index] = a;
        Ok(())
    }

    /// The parent of `b` has got values from it.
    fn changed(&mut self, b: BoxId) {
        let p = self.plan.parent(b);
        self.boxes[p.level][p.index].primitives = false;
    }
}

#[cfg(test)]
mod tests;
