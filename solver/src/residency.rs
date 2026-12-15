//! Out-of-core refinement trees on the GPU (roadmap 0.10): which boxes of a refinement tree stay on the card and
//! which live in the host's memory when the tree does not fit the card.
//!
//! This module is plain arithmetic, so that `nr-run check` can report a plan without a card and the GPU crate
//! (its module `tiers`) follows the same one. A box's buffers are counted by how long their
//! values live:
//! - **persistent**: from one of the box's steps to the next (the state, the parent's earlier state for the band's
//!   time interpolation, the fluid's conserved and primitive variables);
//! - **window**: while the box and its children advance (the states before and after its step, which its children's
//!   bands read, the flux registers);
//! - **scratch**: during its own step only (the Runge–Kutta work arrays), lent from a pool shared by every box;
//! - **fixed**: small buffers that stay on the card whatever the tier (interpolation stencils, NewRad weights).
//!
//! The planner keeps the boxes that step most often on the card: the finest level first (level l steps
//! 2^(L−l) times per coarse step), then the next coarser, as long as the estimate fits the budget. The others live
//! in pinned host memory and are copied in for their steps, for their children's band filling and for the
//! restriction into them; the coarse boxes step least often, so they cost the least to stream.

/// The bytes of one box, by how long they live (see the module notes).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct BoxBytes {
    pub persistent: u64,
    pub window: u64,
    pub scratch: u64,
    pub fixed: u64,
    /// What the box takes on the card in-core (every buffer allocated for the whole run).
    pub in_core: u64,
}

const F64: u64 = 8;

/// Interpolation stencils of a refined box's band in its parent (3n bases, 12n weights).
fn stencil_bytes(n: usize) -> u64 {
    3 * n as u64 * 4 + 12 * n as u64 * F64
}

/// A box of a vacuum (or Maxwell) refinement tree on the GPU (`GpuRefinedTree`): n points per side, nf fields, its
/// parent's points per side (refined boxes), whether it has children, and whether it is the root with a NewRad
/// boundary (which keeps the interior's right-hand side on its faces).
pub fn z4c_box(n: usize, nf: usize, parent_n: Option<usize>, has_kids: bool, newrad_root: bool) -> BoxBytes {
    let s = (nf * n * n * n) as u64 * F64;
    let older = parent_n.map_or(0, |p| (nf * p * p * p) as u64 * F64);
    let m = n.saturating_sub(6) as u64;
    let face = if newrad_root { nf as u64 * 6 * m * m * F64 } else { F64 };
    let fixed = (n * n * n) as u64 * F64 + if parent_n.is_some() { stencil_bytes(n) } else { 0 };
    BoxBytes {
        persistent: s + older,
        window: if has_kids { 2 * s } else { 0 },
        scratch: 3 * s + face,
        fixed,
        // u, r, y0, acc, old, new (every box in-core), the parent's earlier state, the faces
        in_core: 6 * s + older + face + fixed,
    }
}

/// Fields of a refined fluid box's spacetime on the GPU: Z4c's 22 and the fluid's 11 stress-energy fields.
const FLUID_NF: usize = 33;
/// Metric values per cell (fluid.cu's MSZ).
const MSZ: u64 = 53;

/// A box of a refined fluid run on the GPU (`GpuFluidTree`): n points per side (n − 1 cells), its parent's points per
/// side (refined boxes), Cowling (no spacetime), refluxing, whether it has children.
pub fn fluid_box(n: usize, parent_n: Option<usize>, cowling: bool, reflux: bool, has_kids: bool) -> BoxBytes {
    let c = ((n - 1) * (n - 1) * (n - 1)) as u64 * F64;
    let (s, older, w) = if cowling {
        (0, 0, 0)
    } else {
        ((FLUID_NF * n * n * n) as u64 * F64, parent_n.map_or(0, |p| (FLUID_NF * p * p * p) as u64 * F64), (n * n * n) as u64 * F64)
    };
    let refined = parent_n.is_some();
    let up = if refined && reflux { 15 * c } else { 0 };
    let own = if has_kids && reflux { 15 * c } else { 0 };
    let kids = if has_kids { 2 * s + 10 * c } else { 0 };
    let met = MSZ * c;
    let fixed = w + if refined && !cowling { stencil_bytes(n) } else { 0 };
    BoxBytes {
        // the spacetime, the parent's earlier state, u and q (and the cells' metric of the fixed spacetime)
        persistent: s + older + 10 * c + if cowling { met } else { 0 },
        // before and after the step (spacetime and fluid), the registers, the cells' metric of the evolving spacetime
        window: kids + own + up + if cowling { 0 } else { met },
        // the spacetime's right-hand side and two Runge–Kutta states, the fluid's two
        scratch: 3 * s + 10 * c,
        fixed,
        in_core: 4 * s + older + kids + own + up + 20 * c + met + fixed,
    }
}

/// The work arrays a refined fluid run shares between its boxes (sized for the largest): the fluid's rates, the face
/// fluxes, the cells' stress-energy, D and ρ, and the vertex quantities.
pub fn fluid_shared(max_points: usize, max_cells: usize) -> u64 {
    ((5 + 15 + 11 + 2) * max_cells as u64 + 46 * max_points as u64) * F64
}

/// Which boxes stay on the card, and the memory on both sides.
#[derive(Clone, Debug, PartialEq)]
pub struct Plan {
    /// Per level and box: true if it stays on the card.
    pub resident: Vec<Vec<bool>>,
    /// The estimated peak of the card's memory with this plan.
    pub device_bytes: u64,
    /// Pinned host memory of the boxes that live there (their persistent and window buffers).
    pub host_bytes: u64,
    /// The card's memory the tree takes in-core.
    pub in_core_bytes: u64,
    /// The budget the plan was made for.
    pub budget: u64,
}

impl Plan {
    /// Whether every box stays on the card.
    pub fn all_resident(&self) -> bool {
        self.resident.iter().flatten().all(|&r| r)
    }

    /// One line for `nr-run check` and the run's log: which levels stay on the card and the memory on both sides.
    pub fn describe(&self) -> String {
        let gb = |b: u64| b as f64 / 1e9;
        // per level: on the card, in host memory, or split; runs of levels alike are named together
        let state = |lv: &Vec<bool>| match lv.iter().filter(|&&r| r).count() {
            0 => "in host memory".to_string(),
            a if a == lv.len() => "on the card".to_string(),
            a => format!("{a} of {} boxes on the card", lv.len()),
        };
        let mut parts: Vec<String> = Vec::new();
        let mut l = 0;
        while l < self.resident.len() {
            let st = state(&self.resident[l]);
            let mut e = l;
            while e + 1 < self.resident.len() && state(&self.resident[e + 1]) == st {
                e += 1;
            }
            parts.push(if e == l { format!("level {} {st}", l + 1) } else { format!("levels {}–{} {st}", l + 1, e + 1) });
            l = e + 1;
        }
        let over = if self.device_bytes > self.budget { " (more than the budget: even with every box streamed the tree does not fit it)" } else { "" };
        format!(
            "out-of-core: {}; the card about {:.2} GB of a budget of {:.2} GB{over} (in-core it would need {:.2} GB), pinned host memory {:.2} GB",
            parts.join(", "),
            gb(self.device_bytes),
            gb(self.budget),
            gb(self.in_core_bytes),
            gb(self.host_bytes)
        )
    }
}

/// The card's memory with the boxes of `resident` on it (the module notes): everything fixed and shared, the
/// resident boxes' persistent buffers, one window per level among the resident boxes (the box that is advancing
/// there), the largest scratch, and, when some boxes live on the host, the two largest of them with their windows on
/// the card at once (a box stepping and its parent, whose window its band reads; or a child and its parent at the
/// restriction).
fn need(boxes: &[Vec<BoxBytes>], resident: &[Vec<bool>], shared: u64) -> u64 {
    let pairs = || boxes.iter().zip(resident).flat_map(|(lv, r)| lv.iter().zip(r));
    let fixed: u64 = shared + pairs().map(|(b, _)| b.fixed).sum::<u64>();
    let res: u64 = pairs().filter(|&(_, &r)| r).map(|(b, _)| b.persistent).sum();
    let win: u64 = boxes.iter().zip(resident).map(|(lv, r)| lv.iter().zip(r).filter(|&(_, &r)| r).map(|(b, _)| b.window).max().unwrap_or(0)).sum();
    let scr = pairs().map(|(b, _)| b.scratch).max().unwrap_or(0);
    let top2 = |mut v: Vec<u64>| {
        v.sort_unstable_by(|a, b| b.cmp(a));
        v.iter().take(2).sum::<u64>()
    };
    let away = top2(pairs().filter(|&(_, &r)| !r).map(|(b, _)| b.persistent).collect()) + top2(pairs().filter(|&(_, &r)| !r).map(|(b, _)| b.window).collect());
    fixed + res + win + scr + away
}

/// The smallest budget a plan for `boxes` fits: every box in host memory, streamed through the card.
pub fn least_budget(boxes: &[Vec<BoxBytes>], shared: u64) -> u64 {
    need(boxes, &boxes.iter().map(|lv| vec![false; lv.len()]).collect::<Vec<_>>(), shared)
}

/// The plan for `boxes` (per level, per box) with `shared` bytes of shared work arrays on a card with `budget` bytes:
/// boxes are kept on the card finest level first (within a level in index order) until the first that does not fit. When not
/// even streaming every box fits the budget, every box streams and [`Plan::device_bytes`] exceeds the budget (the
/// description says so): a run whose boxes merged into larger ones goes on rather than stopping.
pub fn plan(boxes: &[Vec<BoxBytes>], shared: u64, budget: u64) -> Plan {
    let mut resident: Vec<Vec<bool>> = boxes.iter().map(|lv| vec![false; lv.len()]).collect();
    if least_budget(boxes, shared) <= budget {
        // finest first, and the first box that does not fit ends it: a coarser box never takes the card from a finer
        // one, which steps more often
        'fill: for l in (0..boxes.len()).rev() {
            for i in 0..boxes[l].len() {
                resident[l][i] = true;
                if need(boxes, &resident, shared) > budget {
                    resident[l][i] = false;
                    break 'fill;
                }
            }
        }
    }
    let host_bytes = boxes.iter().zip(&resident).flat_map(|(lv, r)| lv.iter().zip(r)).filter(|&(_, &r)| !r).map(|(b, _)| b.persistent + b.window).sum();
    let in_core_bytes = shared + boxes.iter().flatten().map(|b| b.in_core).sum::<u64>();
    Plan { device_bytes: need(boxes, &resident, shared), host_bytes, in_core_bytes, budget, resident }
}

/// How a run uses the card's memory (`[evolution] out_of_core`, `gpu_memory_budget_gb`).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct GpuMemory {
    /// `out_of_core = "auto"`: a refinement tree larger than the budget keeps some boxes in host memory.
    pub out_of_core: bool,
    /// `gpu_memory_budget_gb`: the budget in bytes instead of the card's free memory less a margin (for tests).
    pub budget: Option<u64>,
}

/// The margin left free on the card when the budget is its free memory (the kernels' modules, the driver's own).
pub const MARGIN_BYTES: u64 = 1_000_000_000;

impl GpuMemory {
    /// The budget on a card with `free` bytes free.
    pub fn budget_for(&self, free: u64) -> u64 {
        self.budget.unwrap_or(free.saturating_sub(MARGIN_BYTES))
    }

    /// The plan when the tree goes out-of-core on a card with `free` bytes free, None when it stays in-core (out-of-core
    /// off, or the tree fits the budget).
    pub fn decide(&self, boxes: &[Vec<BoxBytes>], shared: u64, free: u64) -> Option<Plan> {
        if !self.out_of_core {
            return None;
        }
        let budget = self.budget_for(free);
        let in_core = shared + boxes.iter().flatten().map(|b| b.in_core).sum::<u64>();
        (in_core > budget).then(|| plan(boxes, shared, budget))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The planner keeps the finest boxes on the card first, and the coarse ones go to the host as the budget shrinks.
    #[test]
    fn planner_keeps_the_finest_boxes() {
        // six coarse boxes of 89³, a common region of 145³ and two chain boxes of 109³ (the fine benchmark)
        let mut boxes = Vec::new();
        for l in 0..6 {
            boxes.push(vec![fluid_box(89, if l > 0 { Some(89) } else { None }, false, true, true)]);
        }
        boxes.push(vec![fluid_box(145, Some(89), false, true, true)]);
        boxes.push(vec![fluid_box(109, Some(145), false, true, false), fluid_box(109, Some(145), false, true, false)]);
        let shared = fluid_shared(145 * 145 * 145, 144 * 144 * 144);
        let in_core = shared + boxes.iter().flatten().map(|b| b.in_core).sum::<u64>();
        // the in-core estimate is that of `nr-run check` (about 27 GB): too large for a 24 GB card
        assert!(in_core > 24_000_000_000 && in_core < 30_000_000_000, "{in_core}");
        // with the scratch shared between boxes the whole tree fits a 24 GB card (budget 23 GB): every box resident
        let all = plan(&boxes, shared, 23_000_000_000);
        assert!(all.all_resident() && all.device_bytes < 21_000_000_000, "{}", all.describe());
        let p = plan(&boxes, shared, all.device_bytes - 1);
        assert!(p.device_bytes <= p.budget);
        assert!(p.resident[7].iter().all(|&r| r) && p.resident[6][0], "the finest levels stay: {:?}", p.resident);
        for l in 1..8 {
            // a level is on the card only if every finer one is
            if p.resident[l - 1][0] {
                assert!(p.resident[l].iter().all(|&r| r));
            }
        }
        assert!(!p.all_resident());
        let small = plan(&boxes, shared, 12_000_000_000);
        let on = |p: &Plan| p.resident.iter().flatten().filter(|&&r| r).count();
        assert!(on(&small) < on(&p));
        let tiny = plan(&boxes, shared, 2_000_000_000);
        assert!(on(&tiny) == 0 && tiny.device_bytes > tiny.budget && tiny.describe().contains("more than the budget"));
        // auto: in-core when it fits, a plan when it does not
        let m = GpuMemory { out_of_core: true, budget: None };
        assert!(m.decide(&boxes, shared, 40_000_000_000).is_none());
        assert!(m.decide(&boxes, shared, 24_000_000_000).is_some());
        assert!(GpuMemory::default().decide(&boxes, shared, 1).is_none());
        println!("{}\n{}", all.describe(), p.describe());
    }
}
