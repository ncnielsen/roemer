//! The card's memory of a refined fluid run on the GPU, and refinement trees with RAM expansion: which boxes
//! of the tree stay on the card and which live in the host's memory when the tree does not fit the card.
//!
//! This module is plain arithmetic, so that `roemer check` can estimate the memory and report a plan without a card,
//! and the GPU crate (its module `tiers`) follows the same plan. It counts every buffer `GpuFluidTree` allocates
//! (the fluid, its spacetime, and with them the magnetic field, the table's Y_e and temperature, the leakage's
//! optical depths and the M1 radiation), so that the estimate without RAM expansion is the card's memory the run allocates; the
//! emulated tests check it against the bytes the emulation hands out. A box's buffers are counted by how long their
//! values live:
//! - **persistent**: from one of the box's steps to the next (the state, what the band reads of the parent's earlier state for the
//!   time interpolation, the fluid's conserved and primitive variables, D Y_e, Y_e and ln T, the radiation, the
//!   vector potential; in a Cowling run the cells' metric of the fixed spacetime);
//! - **window**: while the box, its parent or its children advance (what the box's band and ghost cells read of its parent's states before and after
//!   the parent's step, a cube of [`cut_points`] and [`cut_cells`]; the sums of the fluxes at its faces, [`sums_of_faces`]; the cells' metric of the evolving spacetime, which lives from the end of
//!   the box's step to its primitives after its children's restriction);
//! - **scratch**: during its own step only (the Runge–Kutta work arrays), lent to the box that steps;
//! - **fixed**: small buffers that stay on the card whatever the tier (the masks of covered cells, interpolation
//!   stencils, NewRad weights).
//!
//! Without RAM expansion every other buffer of every box is allocated for the whole run, and the work arrays once, for the largest box ([`lent`]);
//! only the leakage's second array of optical depths stays with each box, since it changes places with the first. With RAM expansion (`[device] ram_expansion = true`)
//! the scratch and the windows come from one pool, so they exist once per level instead of once per box, and the
//! planner keeps the boxes that step most often on the card: the finest level first (level l steps 2^(L−l) times
//! per coarse step), then the next coarser, as long as the estimate fits the budget. The others live in pinned host
//! memory and are copied in for their steps, for their children's band filling and for the restriction into them;
//! the coarse boxes step least often, so they cost the least to stream.

use crate::hydro::fluid_cells::Kept;

/// The bytes of one box, by how long they live (see the module notes).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct BoxBytes {
    pub persistent: u64,
    pub window: u64,
    pub scratch: u64,
    pub fixed: u64,
    /// What the box takes on the card without RAM expansion: every buffer but the work arrays it is lent ([`lent`]).
    pub without_expansion: u64,
    /// Its children (for the streaming estimate, [`Plan::to_card`]) and its parent's index, set by [`fluid_bytes`].
    pub children: u64,
    pub parent: usize,
    /// What it keeps of its parent's earlier state (part of `persistent`), and of what its parent's step leaves to it (part of `window`): there from
    /// the parent's step until the box has taken both its own.
    pub older: u64,
    pub from_parent: u64,
    /// The sums of its fluxes over its parent's step (part of `window`): from the first of its two steps to the correction of the parent's cells.
    pub sums: u64,
    /// With children, in the computer's memory and not on the card: its spacetime before the last step it takes in a coarse step.
    pub before: u64,
}

/// The points per side of the cube that a box of `n` points per side reads of its parent for its band: the points it covers, one before and two after
/// them for the cubic interpolation, and one more, since rounding may put the first stencil one point lower.
pub fn cut_points(n: usize) -> usize {
    (n - 1) / 2 + 5
}

/// Faces in the sums of the fluxes where a box of `n` points per side meets its parent: the parent's, and the box's own. Room for the whole of its
/// six sides; those of the active cells are used.
pub fn sums_of_faces(n: usize) -> (usize, usize) {
    let own = 6 * (n - 1) * (n - 1);
    (own / 4, own)
}

/// The parent's cells per side that its ghost cells read: those it covers and one on each side (of the cells' corners: one more).
pub fn cut_cells(n: usize) -> usize {
    (n - 1) / 2 + 2
}

const F64: u64 = 8;

/// Interpolation stencils of a refined box's band in its parent (3n bases, 12n weights).
fn stencil_bytes(n: usize) -> u64 {
    3 * n as u64 * 4 + 12 * n as u64 * F64
}

/// Fields of a refined fluid box's spacetime on the GPU, and the values of the stress-energy at a point.
const FIELDS: u64 = crate::spacetime::z4c::Z4C_FIELDS as u64;
const STRESS: u64 = 11;
/// Metric values per cell (fluid.cu's MSZ), vertex quantities per point (fluid_cells.cu's VSZ), the magnetic
/// field's vertex metric per point (mhd.cu's VMSZ) and face data per cell and axis (FDSZ).
const MSZ: u64 = 53;
const VSZ: u64 = 46;
const VMSZ: u64 = 11;
const FDSZ: u64 = 8;
/// The rest-mass budget's paths (`fluid_budget::PATHS`).
const PATHS: u64 = crate::hydro::fluid_budget::PATHS as u64;

/// What a refined fluid run evolves besides the fluid, for its memory: the flags of `FluidTree`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct FluidPhysics {
    /// No spacetime evolution (the fluid on a fixed metric).
    pub cowling: bool,
    /// Flux registers at the level interfaces.
    pub reflux: bool,
    /// The magnetic field (`[fluid.magnetic]`).
    pub mhd: bool,
    /// A tabulated equation of state (the fluid carries D Y_e).
    pub table: bool,
    /// Neutrino leakage (`[neutrinos] scheme = "leakage"`).
    pub leakage: bool,
    /// M1 neutrino transport (`[neutrinos] scheme = "m1"`).
    pub m1: bool,
    /// The coupling of points and cells to fourth order (`[fluid] coupling = "fourth_order"`: the faces read the points' metric).
    pub fourth: bool,
}

impl FluidPhysics {
    /// The arrays of a box's fluid that are its state.
    pub fn kept(&self) -> Vec<Kept> {
        let mut all = Kept::of_matter(self.mhd, self.table);
        all.extend(Kept::of_neutrinos(self.leakage, self.m1));
        all
    }
}

/// A box of a refined fluid run on the GPU (`GpuFluidTree`): n points per side (n − 1 cells), whether it has a parent and whether it has children,
/// and what the run evolves. Counted in doubles per point P = n³ and
/// per cell C = (n − 1)³ as the GPU allocates them (see the module notes for the lifetimes).
pub fn fluid_box(n: usize, refined: bool, has_kids: bool, ph: &FluidPhysics) -> BoxBytes {
    let p = (n * n * n) as u64;
    let c = ((n - 1) * (n - 1) * (n - 1)) as u64;
    let space = !ph.cowling;
    let up = (refined && ph.reflux) as u64;
    let (tab, leak, m1, mhd, sp) = (ph.table as u64, ph.leakage as u64, ph.m1 as u64, ph.mhd as u64, space as u64);
    // what it keeps of its parent
    let (cp, cc, cn) = (cut_points(n).pow(3) as u64, cut_cells(n).pow(3) as u64, (cut_cells(n) + 1).pow(3) as u64);
    let older = refined as u64 * sp * FIELDS * cp;
    // the sums of the fluxes at its faces, its parent's own and those of the box
    let ((of_parent, of_box), fluxes) = (sums_of_faces(n), 5 + tab + m1 * 15);
    let from_parent = refined as u64 * (sp * 2 * FIELDS * cp + (10 + tab * 2 + m1 * 30) * cc + mhd * 8 * cn) + up * fluxes * of_parent as u64;
    // the cells' metric (and with the field or the coupling to fourth order the points' metric): persistent on a fixed spacetime, a window otherwise
    let metric = MSZ * c + (ph.mhd || ph.fourth) as u64 * VMSZ * p;
    let persistent = sp * FIELDS * p + older + ph.kept().iter().map(|k| k.values(n) as u64).sum::<u64>() + if space { 0 } else { metric };
    let sums = up * fluxes * of_box as u64;
    let window = from_parent + sums + if space { metric } else { 0 };
    // the spacetime's right-hand side, the values at the start of the step (the spacetime's, the fluid's, D Y_e's and the vector potential's), the
    // leakage's second buffer of optical depths
    let depths = leak * 6 * c;
    let scratch = sp * 2 * FIELDS * p + 5 * c + tab * c + mhd * 4 * p + depths;
    // NewRad weights (n³), the covered and composite masks (two 4-byte integers per cell), the band's stencils
    let fixed = (sp * p + c) * F64 + if refined && space { stencil_bytes(n) } else { 0 };
    let (persistent, window, scratch) = (persistent * F64, window * F64, scratch * F64);
    BoxBytes { persistent, window, scratch, fixed, without_expansion: persistent + window + depths * F64 + fixed, older: older * F64, from_parent: from_parent * F64, sums: sums * F64, before: has_kids as u64 * sp * FIELDS * p * F64, ..Default::default() }
}

/// The work arrays a refined fluid run shares between its boxes, sized for the largest box (n points per side): the
/// fluid's rates, the face fluxes, the vertex quantities, the cells' stress-energy (and unless the spacetime is fixed the points'), D and ρ, the budget's arrays;
/// with a table D Y_e's rates and fluxes, with leakage the opacities, with M1 the closures, coefficients, fluxes and
/// substep states, with the field its face and cell fields, face data, gauge scalar and rates.
pub fn fluid_shared(n: usize, ph: &FluidPhysics) -> u64 {
    let p = (n * n * n) as u64;
    let nc = n as u64 - 1;
    let c = nc * nc * nc;
    let (tab, leak, m1, mhd) = (ph.table as u64, ph.leakage as u64, ph.m1 as u64, ph.mhd as u64);
    // (the per-cell path of the budget is a 4-byte integer: half a double)
    let doubles = (5 + 15 + STRESS + 2 + 1) * c + (VSZ + if ph.cowling { 0 } else { STRESS }) * p + 2 * PATHS * nc * nc + 2 * PATHS * nc;
    let extra = tab * 4 * c + leak * 6 * c + m1 * (42 + 15 + 45 + 15 + 15) * c + mhd * (3 * p + 3 * c + 3 * FDSZ * c + p + 4 * p);
    (doubles + extra) * F64 + 4 * c
}

/// The largest single work array of [`fluid_shared`] for a box of n points per side (the vertex quantities, or with M1
/// the face fluxes of the radiation), in bytes: what a work array's growth holds twice for a moment.
pub fn largest_shared_buffer(n: usize, ph: &FluidPhysics) -> u64 {
    let p = (n * n * n) as u64;
    let c = ((n - 1) * (n - 1) * (n - 1)) as u64;
    (VSZ * p).max(if ph.m1 { 45 * c } else { 0 }) * F64
}

/// The layout of a tree for its memory: per level, per box, its points per side and its parent's index.
pub type Layout = Vec<Vec<(usize, usize)>>;

/// The bytes of the boxes of `layout` (per level, per box) and of the shared work arrays.
pub fn fluid_bytes(layout: &Layout, ph: &FluidPhysics) -> (Vec<Vec<BoxBytes>>, u64) {
    let boxes = (0..layout.len())
        .map(|l| {
            (0..layout[l].len())
                .map(|i| {
                    let (n, p) = layout[l][i];
                    let kids = layout.get(l + 1).map_or(0, |next| next.iter().filter(|c| c.1 == i).count());
                    BoxBytes { children: kids as u64, parent: p, ..fluid_box(n, l > 0, kids > 0, ph) }
                })
                .collect()
        })
        .collect();
    let largest = layout.iter().flatten().map(|b| b.0).max().unwrap_or(2);
    (boxes, fluid_shared(largest, ph))
}

/// The work arrays that a box gets for its step without RAM expansion: one set, for the largest box.
pub fn lent(boxes: &[Vec<BoxBytes>]) -> u64 {
    boxes.iter().flatten().map(|b| b.persistent + b.window + b.scratch + b.fixed - b.without_expansion).max().unwrap_or(0)
}

/// The card's memory without RAM expansion: every box's buffers, the one set of arrays lent to them and the shared work arrays.
pub fn bytes_without_expansion(boxes: &[Vec<BoxBytes>], shared: u64) -> u64 {
    shared + lent(boxes) + boxes.iter().flatten().map(|b| b.without_expansion).sum::<u64>()
}

/// The driver's context and the compiled modules on the card, which no allocation of the program shows: about
/// 0.4 GB for a refined fluid run on an RTX 4090 (the measured 16.4 GB of the frontier reproduction's coarse run at its
/// start less the 16.0 GB its buffers and table take, `fluid_memory_is_the_allocations` and the guide).
pub const CONTEXT_BYTES: u64 = 400_000_000;

/// Which boxes stay on the card, and the memory on both sides.
#[derive(Clone, Debug, PartialEq)]
pub struct Plan {
    /// Per level and box: true if it stays on the card.
    pub resident: Vec<Vec<bool>>,
    /// The estimated peak of the card's memory with this plan.
    pub device_bytes: u64,
    /// Pinned host memory: the persistent and window buffers of the boxes that live there, and [`BoxBytes::before`] of every box.
    pub host_bytes: u64,
    /// The card's memory the tree takes without RAM expansion.
    pub bytes_without_expansion: u64,
    /// The budget the plan was made for.
    pub budget: u64,
    /// An estimate of the bytes streamed per coarse step, to the card and back ([`streamed`]).
    pub to_card: u64,
    pub to_host: u64,
}

impl Plan {
    /// Whether every box stays on the card.
    pub fn all_resident(&self) -> bool {
        self.resident.iter().flatten().all(|&r| r)
    }

    /// One line for `roemer check` and the run's log: which levels stay on the card and the memory on both sides.
    pub fn describe(&self) -> String {
        let gb = |b: u64| b as f64 / 1e9;
        if self.all_resident() {
            return format!(
                "RAM expansion: every box on the card, the work arrays pooled: about {:.2} GB of a budget of {:.2} GB (without RAM expansion {:.2} GB), nothing streamed",
                gb(self.device_bytes),
                gb(self.budget),
                gb(self.bytes_without_expansion)
            );
        }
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
            "RAM expansion: {}; the card about {:.2} GB of a budget of {:.2} GB{over} (without RAM expansion {:.2} GB), pinned host memory {:.2} GB, streaming about {:.1} GB to the card and {:.1} GB back per coarse step",
            parts.join(", "),
            gb(self.device_bytes),
            gb(self.budget),
            gb(self.bytes_without_expansion),
            gb(self.host_bytes),
            gb(self.to_card),
            gb(self.to_host)
        )
    }
}

/// With RAM expansion a box has one value on the card in the place of each array that is not there: at most this many bytes a box.
const PLACEHOLDERS: u64 = 40 * F64;

/// The card's memory with the boxes of `resident` on it (the module notes): everything fixed and shared, the
/// resident boxes' persistent buffers, per level one window (the box that is advancing there) and what all children of one box keep of it, the
/// largest scratch, and, when some boxes live on the host, the most that one of them brings: for its own step with what its children keep of it, or
/// with its parent at the restriction.
fn need(boxes: &[Vec<BoxBytes>], resident: &[Vec<bool>], shared: u64) -> u64 {
    let pairs = || boxes.iter().zip(resident).flat_map(|(lv, r)| lv.iter().zip(r));
    let fixed: u64 = shared + pairs().map(|(b, _)| b.fixed).sum::<u64>();
    let res: u64 = pairs().filter(|&(_, &r)| r).map(|(b, _)| b.persistent).sum();
    let own = |b: &BoxBytes| b.window - b.from_parent;
    // the most that the children of one box keep of it on the card
    let siblings = |lv: &[BoxBytes], r: &[bool]| {
        let here = || lv.iter().zip(r).filter(|&(_, &r)| r).map(|(b, _)| b);
        here().map(|b| here().filter(|c| c.parent == b.parent).map(|c| c.from_parent).sum::<u64>()).max().unwrap_or(0)
    };
    let win: u64 = boxes.iter().zip(resident).map(|(lv, r)| lv.iter().zip(r).filter(|&(_, &r)| r).map(|(b, _)| own(b)).max().unwrap_or(0) + siblings(lv, r)).sum();
    let scr = pairs().map(|(b, _)| b.scratch).max().unwrap_or(0);
    // a box in host memory: in its own step with what its children there keep of it and its parent's optical depths (as large as its second array of
    // them), or at the restriction with its parent
    let depths = |b: &BoxBytes| b.without_expansion - b.persistent - b.window - b.fixed;
    let steps_or_gives = |l: usize, i: usize| {
        let b = &boxes[l][i];
        let children: u64 = boxes.get(l + 1).map_or(0, |next| next.iter().zip(&resident[l + 1]).filter(|&(c, &r)| !r && c.parent == i).map(|(c, _)| c.from_parent).sum());
        let parent = (l > 0 && !resident[l - 1][b.parent]).then(|| &boxes[l - 1][b.parent]);
        b.persistent + b.window + (children + parent.map_or(0, depths)).max(parent.map_or(0, |p| p.persistent))
    };
    let away = (0..boxes.len()).flat_map(|l| (0..boxes[l].len()).map(move |i| (l, i))).filter(|&(l, i)| !resident[l][i]).map(|(l, i)| steps_or_gives(l, i)).max().unwrap_or(0);
    fixed + res + win + scr + away + PLACEHOLDERS * boxes.iter().map(Vec::len).sum::<usize>() as u64
}

/// An estimate (on the high side) of the bytes streamed per coarse step with the boxes of `resident` on the card,
/// from what `GpuFluidTree` brings for each operation: a box in host memory at level l steps 2^l times per coarse
/// step; each step brings its persistent buffers (P) and the sums of its fluxes (S) in and out, and what it keeps of its parent (F) in. With K
/// children its other windows (W) go out once, and in for each child; each child's restriction brings P in and out; its primitives once more. As a
/// child its state and S are read for the restriction, and once per parent step its time history and F are written. Per step:
/// in (2 + K)·P + S + K·W + F (+ (P + S)/2 for a refined box), out (2 + K)·P + S, + W with children (+ the time history / 2 + F/2).
/// [`BoxBytes::before`], once per coarse step, is not counted: it is copied without RAM expansion too.
pub fn streamed(boxes: &[Vec<BoxBytes>], resident: &[Vec<bool>]) -> (u64, u64) {
    let (mut inn, mut out) = (0u64, 0u64);
    for (l, (lv, r)) in boxes.iter().zip(resident).enumerate() {
        let steps = 1u64 << l;
        for (b, &on) in lv.iter().zip(r) {
            if on {
                continue;
            }
            let (p, f, s, k) = (b.persistent, b.from_parent, b.sums, b.children);
            let w = b.window - f - s;
            let (child_in, child_out) = if l > 0 { ((p + s) / 2, b.older / 2) } else { (0, 0) };
            inn += steps * ((2 + k) * p + s + k * w + f + child_in);
            out += steps * ((2 + k) * p + s + k.min(1) * w + f / 2 + child_out);
        }
    }
    (inn, out)
}

/// The smallest budget a plan for `boxes` fits: every box in host memory, streamed through the card.
pub fn least_budget(boxes: &[Vec<BoxBytes>], shared: u64) -> u64 {
    need(boxes, &boxes.iter().map(|lv| vec![false; lv.len()]).collect::<Vec<_>>(), shared)
}

/// The plan for `boxes` (per level, per box) with `shared` bytes of shared work arrays on a card with `budget` bytes:
/// boxes are kept on the card finest level first (within a level in index order) until the first that does not fit.
/// When not even streaming every box fits the budget, every box streams and [`Plan::device_bytes`] exceeds the
/// budget (the description says so): a run whose boxes merged into larger ones goes on rather than stopping.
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
    let host_bytes = boxes.iter().zip(&resident).flat_map(|(lv, r)| lv.iter().zip(r)).filter(|&(_, &r)| !r).map(|(b, _)| b.persistent + b.window).sum::<u64>() + boxes.iter().flatten().map(|b| b.before).sum::<u64>();
    let (to_card, to_host) = streamed(boxes, &resident);
    Plan { device_bytes: need(boxes, &resident, shared), host_bytes, bytes_without_expansion: bytes_without_expansion(boxes, shared), budget, resident, to_card, to_host }
}

/// How a run uses the card's memory (`[device] ram_expansion`, `memory_budget_gb`).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct GpuMemory {
    /// `ram_expansion = true`: the work arrays pooled, and a refinement tree larger than the budget keeps some boxes
    /// in host memory.
    pub ram_expansion: bool,
    /// `memory_budget_gb`: the budget in bytes instead of the card's free memory less a margin (for tests, or to
    /// leave room for something else on the card).
    pub budget: Option<u64>,
}

/// The margin left free on the card when the budget is its free memory (the driver's own, fragmentation).
pub const MARGIN_BYTES: u64 = 1_000_000_000;

impl GpuMemory {
    /// The budget on a card with `free` bytes free.
    pub fn budget_for(&self, free: u64) -> u64 {
        self.budget.unwrap_or(free.saturating_sub(MARGIN_BYTES))
    }

    /// The plan on a card with `free` bytes free, None when RAM expansion is off.
    /// With it on the work arrays are always pooled (a layout that fits now may not after boxes merge), and boxes go
    /// to the host only when the budget needs it.
    pub fn decide(&self, boxes: &[Vec<BoxBytes>], shared: u64, free: u64) -> Option<Plan> {
        self.ram_expansion.then(|| plan(boxes, shared, self.budget_for(free)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const FRONTIER: FluidPhysics = FluidPhysics { cowling: false, reflux: true, mhd: true, table: true, leakage: false, m1: true, fourth: false };

    /// The frontier reproduction's coarse layout (`verification/frontier-bns/runs/bns_apr_0000_coarse.toml`): six levels of 65³, the
    /// common region of 105³, and two chain boxes of 69³, or after the merger one of 137³.
    fn frontier(merged: bool) -> Layout {
        let mut l: Layout = vec![vec![(65, 0)]; 6];
        l.push(vec![(105, 0)]);
        l.push(if merged { vec![(137, 0)] } else { vec![(69, 0), (69, 0)] });
        l
    }

    /// The planner keeps the finest boxes on the card first, and the coarse ones go to the host as the budget shrinks;
    /// with the work arrays pooled the frontier run's merged layout fits a 24 GB card with every box on it.
    #[test]
    fn planner_keeps_the_finest_boxes() {
        let (start, s0) = fluid_bytes(&frontier(false), &FRONTIER);
        let (boxes, shared) = fluid_bytes(&frontier(true), &FRONTIER);
        let gb = |b: u64| b as f64 / 1e9;
        // the allocations at the start and after the merger, without the table's 0.33 GB
        for ((b, s), want) in [((&start, s0), 6.72), ((&boxes, shared), 12.38)] {
            let got = gb(bytes_without_expansion(b, s));
            assert!((got - want).abs() < 0.01, "{got}");
        }
        // pooled, every box on the card: within a 24 GB card's budget (its free memory less 1 GB)
        let all = plan(&boxes, shared, 23_000_000_000);
        assert!(all.all_resident() && gb(all.device_bytes) < 20.5, "{}", all.describe());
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
        let small = plan(&boxes, shared, 11_000_000_000);
        let on = |p: &Plan| p.resident.iter().flatten().filter(|&&r| r).count();
        assert!(on(&small) < on(&p));
        let tiny = plan(&boxes, shared, 2_000_000_000);
        assert!(on(&tiny) == 0 && tiny.device_bytes > tiny.budget && tiny.describe().contains("more than the budget"));
        // with the key always a plan (pooled); without it none
        let m = GpuMemory { ram_expansion: true, budget: None };
        assert!(m.decide(&boxes, shared, 40_000_000_000).is_some_and(|p| p.all_resident()));
        assert!(GpuMemory::default().decide(&boxes, shared, 1).is_none());
        println!("{}\n{}\n{}", all.describe(), p.describe(), small.describe());
        // the guide's table: the merged layout on smaller cards
        for gbs in [14.0, 12.0, 11.0, 10.0] {
            let q = plan(&boxes, shared, (gbs * 1e9) as u64);
            println!("budget {gbs} GB: {}", q.describe());
        }
        let q = plan(&start, s0, 23_000_000_000);
        println!("at the start: {}", q.describe());
    }

    /// A merger of two stars without a magnetic field, table or neutrinos (`bns_g2_45km_n96s.toml`): five levels of 133³, one of 121³, and two boxes
    /// of 85³, or after the merger one of 205³.
    #[test]
    fn a_plain_merger_takes_what_it_took() {
        for (finest, want) in [(vec![(85, 0), (85, 0)], 13.90), (vec![(205, 0)], 26.64)] {
            let layout = [vec![vec![(133, 0)]; 5], vec![vec![(121, 0)], finest]].concat();
            let (boxes, shared) = fluid_bytes(&layout, &FluidPhysics { reflux: true, ..Default::default() });
            let got = bytes_without_expansion(&boxes, shared) as f64 / 1e9;
            assert!((got - want).abs() < 0.01, "{got}");
        }
    }
}
