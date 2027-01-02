//! A step of a tree in blocks as one list: the operations of the scheme, for all boxes of a level together, and between them the copies
//! from block to block and from card to card.
//!
//! The scheme's part is the list of `mesh/step.rs` for one box per level, since the boxes of a level read only their parents. [`Plan::new`]
//! puts the copies into it, so that what a card can compute without another's points is computed while those travel. [`Plan::check`] goes
//! through a list without any card and keeps account of which values lie where; it refuses one that reads a point before its latest copy
//! has come. Two computers go through the same list, each for its own blocks.

use super::tree::Patch;
use roemer_core::mesh::join::Edges;
use roemer_core::mesh::step::{Op as Scheme, Plan as SchemePlan, NODES, WEIGHTS};

/// What the copies of a step depend on, besides the number of levels. Entry l of each is about level l and the one above it (the first
/// means nothing).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct Facts {
    /// Some point of level l is restricted into a block of another card.
    pub crossing: Vec<bool>,
    /// Some box has earlier values of its parent for its band.
    pub earlier: Vec<bool>,
    /// The patches still hold the parents' states before their last step (not in new boxes, nor after a move).
    pub knows_last: Vec<bool>,
    /// The bands are filled once more when the parents have taken the points of all their boxes (`mesh::join::Edges::refill`).
    pub refill: bool,
}

/// One operation, for all boxes of a level.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Op {
    /// The states before the step become the start states.
    Begin { level: usize },
    /// The stage's points that need nothing from another card; `wait`: without those that read restricted points still on their way.
    Inner { level: usize, stage: usize, wait: bool },
    /// The stage's other points.
    Border { level: usize, stage: usize, wait: bool },
    /// The bands of what `stage` wrote, from the patches, at the fraction `at` of the parents' step.
    Band { level: usize, stage: usize, at: f64 },
    /// The coarsest box's edge (part of its stages).
    Edge { at: f64 },
    /// The new states, and what the equations ask for at the end.
    Finish { level: usize },
    /// The states after the step are there for the children (in the parents' own arrays, until the children are restricted).
    Keep { level: usize },
    /// The states before the parents' step are the earlier ones from now on.
    Hand { level: usize },
    /// The parents take the points of level l: sent to other cards, done on the same one.
    Restrict { level: usize },
    /// Nothing is remembered of the step but the start states.
    Release { level: usize },
    /// The bands of the states after the step, from the patches of what the parents hold since they took the points of level l.
    Refill { level: usize },

    /// The halos of the states that `stage` reads: sent to other cards, filled from the same one.
    SendHalos { level: usize, stage: usize },
    /// The halos from other cards.
    ReceiveHalos { level: usize, stage: usize },
    /// The patches of the parents' states before their last step are what the patches of the start states held.
    SwapPatches { level: usize },
    /// A state of the parents to the patches of level l: sent, and filled from the same card.
    SendPatches { level: usize, which: Patch },
    /// The patches from other cards.
    ReceivePatches { level: usize, which: Patch },
    /// The points of level l from other cards into the parents' states, or (`started`) into the start states of the step they have begun.
    ReceiveRestricted { level: usize, started: bool },
    /// The same points into the halos of the parents, which were sent before those had come.
    Mend { level: usize },
}

/// The list of one step of the coarsest level.
#[derive(Clone, Debug)]
pub(super) struct Plan {
    pub facts: Facts,
    pub ops: Vec<Op>,
}

impl Plan {
    /// The list for as many levels as `facts` speaks of, checked.
    pub fn new(facts: Facts) -> Result<Self, String> {
        let plan = Self { ops: with_copies(&scheme(&facts), &facts), facts };
        plan.check().map_err(|e| format!("the list of a step in blocks is wrong: {e}"))?;
        Ok(plan)
    }

    /// The list in `slot` if `facts` are what it was made for, else a new one, which is kept there.
    pub fn kept(slot: &mut Option<Self>, facts: Facts) -> Result<&Self, String> {
        if slot.as_ref().is_none_or(|p| p.facts != facts) {
            *slot = Some(Self::new(facts)?);
        }
        Ok(slot.as_ref().expect("just made"))
    }

    pub fn ops(&self) -> &[Op] {
        &self.ops
    }

    /// Err: the first operation that has not what it needs, or what the list leaves undone.
    pub fn check(&self) -> Result<(), String> {
        let of_scheme: Vec<Scheme> = self.ops.iter().filter_map(Op::scheme).collect();
        let whole = scheme(&self.facts);
        if let Some(n) = (0..of_scheme.len().max(whole.ops().len())).find(|&n| of_scheme.get(n) != whole.ops().get(n)) {
            return Err(format!("operation {n} of the scheme is {:?}, not {:?}", of_scheme.get(n), whole.ops().get(n)));
        }
        let mut books = Books::new(&self.facts);
        for (n, op) in self.ops.iter().enumerate() {
            books.enter(op).map_err(|e| format!("operation {n}, {op:?}: {e}"))?;
        }
        books.close()
    }
}

/// The scheme's list for these levels, each as if it were one box.
fn scheme(facts: &Facts) -> SchemePlan {
    let mut edges = Edges::default();
    edges.refill = facts.refill;
    SchemePlan::with_edges(vec![vec![0]; facts.crossing.len()], edges)
}

/// The scheme's list with the copies in it.
fn with_copies(scheme: &SchemePlan, facts: &Facts) -> Vec<Op> {
    let levels = facts.crossing.len();
    let (mut earlier, mut knows_last) = (facts.earlier.clone(), facts.knows_last.clone());
    // per level: its patches that are on their way; whether restricted points of the next level are on theirs to it
    let (mut on_the_way, mut owed) = (vec![Vec::new(); levels], vec![false; levels]);
    let mut wait = false;
    let mut ops = Vec::new();
    for op in scheme.ops() {
        let level = op.of().level;
        let finer = Some(level + 1).filter(|l| *l < levels);
        match *op {
            Scheme::Begin { .. } => {
                if let Some(l) = finer.filter(|l| earlier[*l]) {
                    if knows_last[l] {
                        ops.push(Op::SwapPatches { level: l });
                    } else {
                        // (it takes the room in which the parents' own patches may still lie)
                        ops.extend(on_the_way[level].drain(..).map(|which| Op::ReceivePatches { level, which }));
                        ops.extend([Op::SendPatches { level: l, which: Patch::Older }, Op::ReceivePatches { level: l, which: Patch::Older }]);
                    }
                }
                ops.push(Op::Begin { level });
            }
            Scheme::Rates { stage, .. } => {
                // at the start of a step: what the finer level restricted may still be on its way, as well as what the parents sent
                wait = stage == 0 && owed[level];
                ops.extend([Op::SendHalos { level, stage }, Op::Inner { level, stage, wait }]);
                if stage == 0 {
                    ops.extend(on_the_way[level].drain(..).map(|which| Op::ReceivePatches { level, which }));
                }
                if wait {
                    ops.push(Op::ReceiveRestricted { level: level + 1, started: true });
                }
                ops.push(Op::ReceiveHalos { level, stage });
                if wait {
                    ops.push(Op::Mend { level });
                    owed[level] = false;
                }
                if let Some(l) = finer.filter(|_| stage == 0) {
                    ops.push(Op::SendPatches { level: l, which: Patch::Old });
                    on_the_way[l].push(Patch::Old);
                    knows_last[l] = true;
                }
            }
            Scheme::Combine { stage, .. } => ops.push(Op::Border { level, stage, wait }),
            // (the stage whose values wait for their band: the last one computed)
            Scheme::Band { at, .. } => {
                let stage = ops.iter().rev().find_map(|o| if let Op::Border { stage, .. } = o { Some(*stage) } else { None }).expect("a stage before a band");
                ops.push(Op::Band { level, stage, at });
            }
            Scheme::Edge { at, .. } => ops.push(Op::Edge { at }),
            Scheme::Finish { .. } => ops.push(Op::Finish { level }),
            Scheme::Keep { .. } => {
                ops.push(Op::Keep { level });
                let l = finer.expect("kept for the children");
                ops.push(Op::SendPatches { level: l, which: Patch::New });
                on_the_way[l].push(Patch::New);
            }
            Scheme::Hand { .. } => {
                ops.push(Op::Hand { level });
                earlier[level] = true;
            }
            Scheme::Inject { .. } => {
                // these points may be among those that the next finer level restricts
                if std::mem::take(&mut owed[level]) {
                    ops.push(Op::ReceiveRestricted { level: level + 1, started: false });
                }
                ops.push(Op::Restrict { level });
                owed[level - 1] = facts.crossing[level];
            }
            Scheme::Refill { .. } => {
                // the patches are filled from the points' owners, which must have all that was restricted
                if std::mem::take(&mut owed[level - 1]) {
                    ops.push(Op::ReceiveRestricted { level, started: false });
                }
                let which = Patch::Taken;
                ops.extend([Op::SendPatches { level, which }, Op::ReceivePatches { level, which }, Op::Refill { level }]);
            }
            Scheme::Release { .. } => ops.push(Op::Release { level }),
            _ => unreachable!("the scheme here is always that of the vacuum"),
        }
    }
    if owed[0] {
        ops.push(Op::ReceiveRestricted { level: 1, started: false });
    }
    ops
}

impl Op {
    /// The operation of the scheme it carries out; None for a copy.
    fn scheme(&self) -> Option<Scheme> {
        let b = |level| roemer_core::mesh::step::BoxId { level, index: 0 };
        Some(match *self {
            Op::Begin { level } => Scheme::Begin { b: b(level) },
            Op::Inner { level, stage, .. } => Scheme::Rates { b: b(level), stage },
            Op::Border { level, stage, .. } => Scheme::Combine { b: b(level), stage },
            Op::Band { level, at, .. } => Scheme::Band { b: b(level), at },
            Op::Edge { at } => Scheme::Edge { b: b(0), at },
            Op::Finish { level } => Scheme::Finish { b: b(level) },
            Op::Keep { level } => Scheme::Keep { b: b(level) },
            Op::Hand { level } => Scheme::Hand { b: b(level) },
            Op::Restrict { level } => Scheme::Inject { b: b(level) },
            Op::Release { level } => Scheme::Release { b: b(level) },
            Op::Refill { level } => Scheme::Refill { b: b(level) },
            Op::SendHalos { .. } | Op::ReceiveHalos { .. } | Op::SwapPatches { .. } | Op::SendPatches { .. } | Op::ReceivePatches { .. } | Op::ReceiveRestricted { .. } | Op::Mend { .. } => return None,
        })
    }
}

/// Which values a halo holds: of the step that began at `time`, those that `stage` reads; `whole`: also the points that the finer level
/// restricted.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Halo {
    time: i64,
    stage: usize,
    whole: bool,
}

/// What is known of a level's blocks. Times in whole numbers: the finest level's step is 2.
#[derive(Clone, Debug, Default)]
struct Account {
    /// The time of the states, and of the start states (from the step before, until the next one begins).
    time: i64,
    start: Option<i64>,
    in_step: bool,
    finished: bool,
    /// The stage whose values the blocks hold, whether their band is filled, and how much of that stage is computed.
    stage: usize,
    filled: bool,
    inner: Option<bool>,
    /// Points restricted from the finer level have not come from other cards; the finer level has changed the states.
    owed: bool,
    restricted: bool,
    /// The halos from blocks of the same card, and from other cards.
    near: Option<Halo>,
    far: Option<Halo>,
    /// The times of the parents' states in the patches ([`Patch`] in its order), from the same card and from others.
    patches: [[Option<i64>; 2]; 4],
}

/// What lies in a room of the mail.
#[derive(Clone, Copy, Debug, PartialEq)]
enum Letter {
    Halos { level: usize, halo: Halo },
    Patches { level: usize, which: Patch, time: i64 },
    /// `placed`: the points are in the parents' states, but not yet in their halos.
    Restricted { level: usize, placed: bool },
}

/// The books of [`Plan::check`].
struct Books<'a> {
    facts: &'a Facts,
    levels: Vec<Account>,
    earlier: Vec<bool>,
    /// Halos; the parents' states before their step; those after it, and before their last; restricted points.
    rooms: [Option<Letter>; 4],
}

const HALOS: usize = 0;
const RESTRICTED: usize = 3;

fn room_of(which: Patch) -> usize {
    match which {
        Patch::Old => 1,
        Patch::New | Patch::Older | Patch::Taken => 2,
    }
}

fn need(ok: bool, what: &'static str) -> Result<(), &'static str> {
    if ok { Ok(()) } else { Err(what) }
}

impl<'a> Books<'a> {
    fn new(facts: &'a Facts) -> Self {
        let n = facts.crossing.len();
        let mut me = Self { facts, levels: vec![Account::default(); n], earlier: facts.earlier.clone(), rooms: [None; 4] };
        for l in 1..n {
            let before = -me.step(l - 1);
            if facts.earlier[l] {
                me.levels[l - 1].start = Some(before);
            }
            if facts.knows_last[l] {
                me.levels[l].patches[Patch::Old as usize] = [Some(before); 2];
            }
        }
        me
    }

    fn step(&self, level: usize) -> i64 {
        1i64 << (self.levels.len() - level)
    }

    /// Put a letter into a room, which must be empty, and so must be that of the halos: what stays on its card goes through it.
    fn post(&mut self, room: usize, letter: Letter) -> Result<(), &'static str> {
        need(self.rooms[room].is_none() && self.rooms[HALOS].is_none(), "the mail still holds something that has not been fetched")?;
        self.rooms[room] = Some(letter);
        Ok(())
    }

    fn enter(&mut self, op: &Op) -> Result<(), &'static str> {
        let n = self.levels.len();
        let mut a = self.levels.get(op.level()).ok_or("there is no such level")?.clone();
        let l = op.level();
        need(l > 0 || !op.has_parents(), "the coarsest level has no parents")?;
        let now = |a: &Account, stage: usize| Halo { time: a.start.unwrap_or(i64::MIN), stage, whole: true };
        match *op {
            Op::Begin { .. } => {
                need(!a.in_step, "the level is already in a step")?;
                a = Account { time: a.time, start: Some(a.time), in_step: true, filled: true, owed: a.owed, patches: a.patches, ..Account::default() };
            }
            Op::SendHalos { stage, .. } => {
                need(a.in_step && a.stage == stage && a.filled && !a.finished && a.inner.is_none(), "the blocks do not hold this stage's values, or their band is not filled")?;
                let halo = Halo { whole: !a.owed, ..now(&a, stage) };
                self.post(HALOS, Letter::Halos { level: l, halo })?;
                a.near = Some(halo);
            }
            Op::ReceiveHalos { stage, .. } => {
                let Some(Letter::Halos { level, halo }) = self.rooms[HALOS].take() else { return Err("no halos have been sent") };
                need(level == l && halo.stage == stage && a.stage == stage, "the halos in the mail are others")?;
                a.far = Some(halo);
            }
            Op::Inner { stage, wait, .. } => {
                need(a.in_step && a.stage == stage && a.filled && !a.finished && a.inner.is_none(), "the blocks do not hold this stage's values, or it has been computed")?;
                need(a.near.is_some_and(|h| (Halo { whole: true, ..h }) == now(&a, stage)), "the halos from the same card are not this stage's")?;
                need(wait || (!a.owed && a.near.is_some_and(|h| h.whole)), "restricted points have not come")?;
                a.inner = Some(wait);
            }
            Op::Border { stage, wait, .. } => {
                need(a.in_step && a.stage == stage && a.inner == Some(wait), "the inner points of this stage are not computed, or others were left")?;
                need(!a.owed, "restricted points have not come")?;
                need(a.near == Some(now(&a, stage)) && a.far == a.near, "the halos are not this stage's, or lack restricted points")?;
                (a.inner, a.stage) = (None, stage + 1);
                // (a refined level's band waits for its parents; the coarsest has none)
                a.filled = l == 0;
            }
            Op::Band { stage, at, .. } => {
                need(!a.filled && a.stage == stage + 1, "no band of this stage waits")?;
                let up = &self.levels[l - 1];
                let start = up.start.filter(|_| up.in_step).ok_or("the parents are not in a step")?;
                let holds = |which: Patch, time: i64| a.patches[which as usize] == [Some(time); 2];
                need(holds(Patch::Old, start), "the patches lack the parents' states before their step")?;
                need(holds(Patch::New, start + self.step(l - 1)), "the patches lack the parents' states after their step")?;
                need(!self.earlier[l] || holds(Patch::Older, start - self.step(l - 1)), "the patches lack the parents' states before their last step")?;
                let here = a.start.ok_or("not in a step")? as f64 + NODES[stage + 1] * self.step(l) as f64;
                need(start as f64 + at * self.step(l - 1) as f64 == here, "the band is for another time")?;
                a.filled = true;
            }
            Op::Edge { .. } => {}
            Op::Finish { .. } => {
                need(a.in_step && a.stage == WEIGHTS.len() && a.filled && !a.finished, "the new values are not ready")?;
                (a.finished, a.time) = (true, a.time + self.step(l));
            }
            Op::Keep { .. } => need(a.finished && !a.restricted, "the step is not finished, or its values are gone")?,
            Op::Hand { .. } => self.earlier[l] = true,
            Op::Restrict { .. } => {
                need(!a.in_step && !a.owed, "the level is in a step, or lacks points of its own")?;
                need(self.levels[l - 1].finished, "the parents have not finished their step")?;
                need(!self.levels[l - 1].owed, "the parents still lack the last points")?;
                if self.facts.crossing[l] {
                    self.post(RESTRICTED, Letter::Restricted { level: l, placed: false })?;
                } else {
                    need(self.rooms[HALOS].is_none(), "the mail still holds something that has not been fetched")?;
                }
                (self.levels[l - 1].owed, self.levels[l - 1].restricted) = (self.facts.crossing[l], true);
            }
            Op::Release { .. } => {
                need(a.finished, "the step is not finished")?;
                (a.in_step, a.finished, a.stage) = (false, false, 0);
            }
            Op::Refill { .. } => {
                need(!a.in_step && !a.owed, "the level is in a step, or lacks points of its own")?;
                need(a.patches[Patch::Taken as usize] == [Some(a.time); 2], "the patches lack what the parents hold since they took the points")?;
            }
            Op::SwapPatches { .. } => {
                need(!self.rooms.iter().flatten().any(|r| matches!(r, Letter::Patches { level, .. } if *level == l)), "patches are on their way")?;
                a.patches.swap(Patch::Older as usize, Patch::Old as usize);
            }
            Op::SendPatches { which, .. } => {
                let up = &self.levels[l - 1];
                let time = match which {
                    // (the start states of the last step; the new step's take their place)
                    Patch::Older => up.start.filter(|_| !up.in_step),
                    // taken from filled halos too
                    Patch::Old => up.start.filter(|_| up.in_step && !up.owed && up.near.is_some_and(|h| h == now(up, h.stage)) && up.far == up.near && up.stage == 0),
                    Patch::New => Some(up.time).filter(|_| up.finished && !up.restricted),
                    Patch::Taken => Some(up.time).filter(|_| up.finished && up.restricted && !up.owed),
                };
                let time = time.ok_or("the parents do not hold this state, or not in their halos")?;
                self.post(room_of(which), Letter::Patches { level: l, which, time })?;
                a.patches[which as usize] = [Some(time), None];
                // (these two lie in the same place)
                match which {
                    Patch::New => a.patches[Patch::Taken as usize] = [None; 2],
                    Patch::Taken => a.patches[Patch::New as usize] = [None; 2],
                    _ => {}
                }
            }
            Op::ReceivePatches { which, .. } => {
                let Some(Letter::Patches { level, which: sent, time }) = self.rooms[room_of(which)].take() else { return Err("no such patches have been sent") };
                need(level == l && sent == which, "the patches in the mail are others")?;
                a.patches[which as usize][1] = Some(time);
            }
            Op::ReceiveRestricted { started, .. } => {
                need(self.rooms[RESTRICTED] == Some(Letter::Restricted { level: l, placed: false }), "no such points have been sent, or they have been fetched")?;
                let up = &mut self.levels[l - 1];
                need(up.owed && if started { up.in_step && up.stage == 0 } else { !up.in_step || up.finished }, "the parents' states are elsewhere")?;
                up.owed = false;
                self.rooms[RESTRICTED] = started.then_some(Letter::Restricted { level: l, placed: true });
            }
            Op::Mend { .. } => {
                need(l + 1 < n && self.rooms[RESTRICTED] == Some(Letter::Restricted { level: l + 1, placed: true }), "no restricted points wait for the halos")?;
                let sent = Halo { whole: false, ..now(&a, 0) };
                need(a.stage == 0 && a.near == Some(sent) && a.far == Some(sent), "the halos to be mended are not all there")?;
                (a.near, a.far) = (Some(now(&a, 0)), Some(now(&a, 0)));
                self.rooms[RESTRICTED] = None;
            }
        }
        self.levels[l] = a;
        Ok(())
    }

    /// At the end of the list: every level has arrived, and nothing is on its way.
    fn close(self) -> Result<(), String> {
        if let Some(letter) = self.rooms.iter().flatten().next() {
            return Err(format!("{letter:?} is never fetched"));
        }
        let end = self.step(0);
        match self.levels.iter().position(|a| a.in_step || a.owed || a.time != end) {
            Some(l) => Err(format!("level {l} is not at the end of the step")),
            None => Ok(()),
        }
    }
}

impl Op {
    /// The level whose blocks it changes, or (for what a level gives to its parents) that level.
    pub fn level(&self) -> usize {
        match *self {
            Op::Edge { .. } => 0,
            Op::Begin { level } | Op::Finish { level } | Op::Keep { level } | Op::Hand { level } | Op::Restrict { level } | Op::Release { level } | Op::Refill { level } => level,
            Op::Inner { level, .. } | Op::Border { level, .. } | Op::Band { level, .. } | Op::SendHalos { level, .. } | Op::ReceiveHalos { level, .. } => level,
            Op::SwapPatches { level } | Op::SendPatches { level, .. } | Op::ReceivePatches { level, .. } | Op::ReceiveRestricted { level, .. } | Op::Mend { level } => level,
        }
    }

    /// Whether it joins the level to the one above.
    fn has_parents(&self) -> bool {
        matches!(self, Op::Band { .. } | Op::Hand { .. } | Op::Restrict { .. } | Op::Refill { .. } | Op::SwapPatches { .. } | Op::SendPatches { .. } | Op::ReceivePatches { .. } | Op::ReceiveRestricted { .. })
    }
}
