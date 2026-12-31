//! Which boxes of a run wait on the card and which in main memory, how thick their windows are, and what that takes. The run follows the
//! plan, so that `roemer check` tells the very numbers of the run.

use super::super::cuts::Brick;
use super::super::layout::BoxAt;
use super::super::run::size;
use super::lane::Sizes;
use super::windows::{around, between_faces, Room, Window};
use super::Moved;
use crate::cosmology::GHOST;
use crate::refine_tree::{stencil_values, RESTRICT_FROM};
use crate::BAND;
use roemer_core::spacetime::z4c::Z4C_FIELDS;

const F64: u64 = 8;

/// The thicknesses that are tried, in new planes per window: thinner windows take less of the card and more launches.
const THICK: [usize; 7] = [48, 32, 24, 16, 12, 8, 4];

/// Windows of a box of `n` points per side if the card has room.
fn preferred(n: usize) -> usize {
    n.div_ceil(6).clamp(16, 48)
}

/// How a run is asked to use the card.
#[derive(Clone, Copy, Debug)]
pub struct Ask {
    /// Bytes of the card that it may take.
    pub budget: u64,
    /// New planes per window; None: the plan chooses.
    pub thick: Option<usize>,
    /// So many boxes stay on the card, the finest first, whether they fit or not; None: as many as fit.
    pub on_card: Option<usize>,
}

impl Ask {
    /// The plan chooses.
    pub fn within(budget: u64) -> Self {
        Self { budget, thick: None, on_card: None }
    }
}

/// A part of a box's band, and the brick of its parent that its stencils read.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Face {
    pub points: Brick,
    pub patch: Brick,
}

/// How a box takes values from its parent: the stencils per axis, and the six parts of its band.
#[derive(Clone, Debug)]
pub struct Join {
    pub base: Vec<i32>,
    pub weights: Vec<f64>,
    pub faces: Vec<Face>,
}

impl Join {
    fn new(b: &BoxAt, parent: &BoxAt) -> Result<Self, String> {
        let (n, reach) = (b.n, b.join.points());
        let (base, weights) = stencil_values(n, b.h, b.origin, parent.n, parent.h, parent.origin, false, b.join).map_err(|e| format!("box at {:?}: {e}", b.origin))?;
        // what is left of the box after the faces before
        let mut rest = Brick { lo: [0; 3], hi: [n; 3] };
        let mut faces = Vec::new();
        for a in 0..3 {
            let (mut low, mut high) = (rest, rest);
            low.hi[a] = BAND.min(n);
            high.lo[a] = n.saturating_sub(BAND).max(low.hi[a]);
            (rest.lo[a], rest.hi[a]) = (low.hi[a], high.lo[a]);
            faces.extend([low, high].into_iter().filter(|p| p.points() > 0));
        }
        let patch = |p: &Brick| {
            let of = |a: usize| base[a * n + p.lo[a]..a * n + p.hi[a]].iter().map(|v| *v as usize);
            Brick { lo: std::array::from_fn(|a| of(a).min().unwrap_or(0)), hi: std::array::from_fn(|a| of(a).max().unwrap_or(0) + reach) }
        };
        let faces = faces.into_iter().map(|points| Face { points, patch: patch(&points) }).collect();
        Ok(Self { base, weights, faces })
    }

    /// Bytes on the card: the stencils, the band's points in every window of each stage, and three states of the parent.
    fn bytes(&self, nf: usize) -> u64 {
        let points: usize = self.faces.iter().map(|f| f.points.points()).sum();
        let patches: usize = self.faces.iter().map(|f| f.patch.points()).sum();
        4 * (self.base.len() + 4 * points) as u64 + F64 * (self.weights.len() + 3 * nf * patches) as u64
    }
}

/// One box.
#[derive(Clone, Debug)]
pub struct BoxPlan {
    pub at: BoxAt,
    pub on_card: bool,
    pub children: bool,
    pub windows: Vec<Window>,
    /// None: the coarsest.
    pub join: Option<Join>,
}

impl BoxPlan {
    /// Bytes of its state, with the one before its step for its children.
    fn home(&self, nf: usize) -> u64 {
        F64 * (nf * self.at.n.pow(3) * (1 + self.children as usize)) as u64
    }

    /// Points per side that it restricts into its parent.
    pub fn restricted(&self) -> usize {
        self.at.n.saturating_sub(2 * RESTRICT_FROM).div_ceil(2)
    }

    fn sizes(&self, nf: usize) -> Sizes {
        let (room, plane) = (Room::of(&self.windows), nf * self.at.n.pow(2));
        let copied = if self.on_card { 0 } else { plane };
        Sizes { stored: room.stored * plane, dense: room.launched * plane, load: room.load * copied, save: room.save * copied, restricted: 0 }
    }
}

/// What a run with RAM expansion takes.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Takes {
    /// Bytes on the card, and in main memory beside what a run without RAM expansion holds there.
    pub card: u64,
    pub host: u64,
    /// Bytes over the bus in a step of the coarsest level.
    pub moved: Moved,
}

/// A refinement tree, or one grid with outer faces.
#[derive(Clone, Debug)]
pub struct Plan {
    pub levels: Vec<Vec<BoxPlan>>,
    pub sizes: Sizes,
    pub takes: Takes,
}

impl Plan {
    /// The boxes `levels` with `nf` fields; `newrad`: the coarsest has fall-off weights. The finest boxes stay on the card as long as they
    /// fit, since they step most often.
    pub fn new(levels: &[Vec<BoxAt>], nf: usize, newrad: bool, ask: &Ask) -> Result<Self, String> {
        let mut least = u64::MAX;
        let tried: &[usize] = if ask.thick.is_some() { &THICK[..1] } else { &THICK };
        for &thick in tried {
            let mut plan = Self::in_ram(levels, nf, newrad, |n| ask.thick.unwrap_or(preferred(n).min(thick)))?;
            least = least.min(plan.takes.card);
            if let Some(most) = ask.on_card {
                plan.levels.iter_mut().rev().flatten().take(most).for_each(|b| b.on_card = true);
                plan.count(nf, newrad);
                return Ok(plan);
            }
            if plan.takes.card > ask.budget {
                continue;
            }
            for l in (0..levels.len()).rev() {
                for i in 0..levels[l].len() {
                    plan.levels[l][i].on_card = true;
                    plan.count(nf, newrad);
                    if plan.takes.card > ask.budget {
                        plan.levels[l][i].on_card = false;
                        plan.count(nf, newrad);
                        return Ok(plan);
                    }
                }
            }
            return Ok(plan);
        }
        Err(format!("RAM expansion needs at least {} of the card for the windows of the largest box and the bands of the refined ones; the budget is {}", size(least), size(ask.budget)))
    }

    fn in_ram(levels: &[Vec<BoxAt>], nf: usize, newrad: bool, thick: impl Fn(usize) -> usize) -> Result<Self, String> {
        let mut all = Vec::new();
        for (l, level) in levels.iter().enumerate() {
            let one = |(i, b): (usize, &BoxAt)| {
                let join = l.checked_sub(1).map(|up| Join::new(b, &levels[up][b.parent])).transpose()?;
                let children = levels.get(l + 1).is_some_and(|below| below.iter().any(|c| c.parent == i));
                Ok::<_, String>(BoxPlan { at: *b, on_card: false, children, windows: between_faces(b.n, thick(b.n)), join })
            };
            all.push(level.iter().enumerate().map(one).collect::<Result<Vec<_>, _>>()?);
        }
        let mut plan = Self { levels: all, sizes: Sizes::default(), takes: Takes::default() };
        plan.count(nf, newrad);
        Ok(plan)
    }

    /// Work out [`Plan::sizes`] and [`Plan::takes`].
    fn count(&mut self, nf: usize, newrad: bool) {
        let (mut sizes, mut takes) = (Sizes::default(), Takes::default());
        // (the outer weights; without them one value)
        takes.card = F64 * if newrad { self.levels[0][0].at.n.pow(3) } else { 1 } as u64;
        for (l, level) in self.levels.iter().enumerate() {
            for b in level {
                sizes = sizes.most(b.sizes(nf));
                takes.card += b.join.as_ref().map_or(0, |j| j.bytes(nf));
                if b.on_card {
                    takes.card += b.home(nf);
                    if l > 0 && !self.levels[l - 1][b.at.parent].on_card {
                        let points = nf * b.restricted().pow(3);
                        sizes.restricted = sizes.restricted.max(points);
                        takes.moved.to_host += (1 << (l - 1)) * F64 * points as u64;
                    }
                } else {
                    takes.host += b.home(nf);
                    let state = F64 * (nf * b.at.n.pow(3)) as u64;
                    takes.moved += Moved { to_card: state, to_host: state }.times(1 << l);
                }
            }
        }
        takes.card += sizes.bytes();
        (self.sizes, self.takes) = (sizes, takes);
    }

    /// For the run's log and `roemer check`.
    pub fn describe(&self) -> String {
        let level = |(l, level): (usize, &Vec<BoxPlan>)| {
            let on = level.iter().filter(|b| b.on_card).count();
            let where_ = match on {
                0 => "in main memory".to_string(),
                _ if on == level.len() => "on the card".to_string(),
                _ => format!("on the card ({on} of {} boxes) and in main memory", level.len()),
            };
            format!("level {} {where_}", l + 1)
        };
        format!("RAM expansion: {}; {}", self.levels.iter().enumerate().map(level).collect::<Vec<_>>().join(", "), self.takes.describe())
    }
}

impl Takes {
    pub fn describe(&self) -> String {
        format!(
            "{} of the card, {} of main memory beside the run's own state; {} to the card and {} back in a step of the coarsest level",
            size(self.card), size(self.host), size(self.moved.to_card), size(self.moved.to_host)
        )
    }
}

/// A periodic box.
#[derive(Clone, Debug)]
pub struct PeriodicPlan {
    pub n: usize,
    pub windows: Vec<Window>,
    pub sizes: Sizes,
    /// Values of the primitives and of the planes before their halos.
    pub primitives: usize,
    pub takes: Takes,
}

/// Values of the primitive state.
const PRIMITIVES: usize = 4;

impl PeriodicPlan {
    pub fn new(n: usize, nf: usize, ask: &Ask) -> Result<Self, String> {
        let mut least = u64::MAX;
        let tried: &[usize] = if ask.thick.is_some() { &THICK[..1] } else { &THICK };
        for &thick in tried {
            let plan = Self::of(n, nf, ask.thick.unwrap_or(preferred(n).min(thick)));
            least = least.min(plan.takes.card);
            if plan.takes.card <= ask.budget {
                return Ok(plan);
            }
        }
        Err(format!("RAM expansion needs at least {} of the card for the windows of the periodic box; the budget is {}", size(least), size(ask.budget)))
    }

    fn of(n: usize, nf: usize, thick: usize) -> Self {
        let windows = around(n, thick);
        let (room, padded, plane) = (Room::of(&windows), (n + 2 * GHOST).pow(2), nf * n * n);
        // (the halos across y and z go through the dense array)
        let halo = room.load.max(room.launched) * GHOST * (n + 2 * GHOST);
        let sizes = Sizes {
            stored: room.stored * padded * nf,
            dense: nf * (room.launched * padded).max(halo),
            load: room.load * plane,
            save: room.save * plane,
            restricted: 0,
        };
        let primitives = if nf > Z4C_FIELDS { PRIMITIVES * room.stored * padded } else { 1 };
        let state = |planes: usize| F64 * (nf * n * n * planes) as u64;
        let loaded: usize = windows.iter().map(|w| w.load.len()).sum();
        let wrapped = loaded - n;
        let takes = Takes { card: sizes.bytes() + F64 * primitives as u64, host: state(n + wrapped), moved: Moved { to_card: state(loaded), to_host: state(n) } };
        Self { n, windows, sizes, primitives, takes }
    }

    pub fn describe(&self) -> String {
        format!("RAM expansion: the periodic box in main memory, {} windows; {}", self.windows.len(), self.takes.describe())
    }
}
