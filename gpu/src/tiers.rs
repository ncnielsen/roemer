//! Out-of-core refinement trees (roadmap 0.10): the boxes of a [`crate::GpuRefinedTree`] or [`crate::GpuFluidTree`]
//! in two tiers, the card and pinned host memory, so that a tree larger than the card runs with the same results bit
//! for bit (the same kernels in the same order; only where the values wait between uses changes).
//!
//! **What stays on the card.** The plan (`numerical_relativity::residency::plan`) keeps the boxes that step most
//! often on the card, the finest level first; the others live in host memory. Every buffer of a box belongs to a
//! [`Slot`] that knows how long its values live: *persistent* (the state, the parent's earlier state, the fluid's
//! variables), *window* (the states before and after the box's step, which its children's bands read while they
//! step, and the flux registers) or *scratch* (the Runge–Kutta work arrays of one step). Scratch is lent from a pool
//! shared by every box, on the card or not, so the work arrays of a step exist once instead of once per box.
//!
//! **How a box on the host steps.** Each operation brings the slots it uses onto the card ([`Tiers::bring`], with the
//! access it needs: a slot that is only written is not copied in), and afterwards the box gives them back
//! ([`Tiers::park`]): written slots are copied to the host, read-only ones are simply dropped. The operations are
//! those of the in-core code: the box's own step (its state, its time history, its parent's states for the band),
//! each child's step (the box's states before and after its step), the restriction of each child into it (its state)
//! and the refluxing. A box on the card keeps its slots there throughout.
//!
//! **The host tier** is [`Home`]: pinned host memory now. A third tier (files on an NVMe disk for the coarsest
//! levels) would be another variant of it with the same three operations; [`TierStats`] counts the bytes written to
//! the host tier so that its wear can be judged before one is built.
//!
//! The card's memory goes through one pool ([`Tiers::take`], [`Tiers::give`]) that keeps freed buffers for reuse
//! and frees them when a new buffer would pass the plan's limit; it records the peak, so tests can check that a run
//! stayed within its budget.

use crate::device::{self, CudaSlice};
use crate::{Gpu, Pinned};
use numerical_relativity::residency::{BoxBytes, GpuMemory, Plan};

fn err(e: device::DriverError) -> String {
    format!("{e:?}")
}

/// How an operation uses a slot: reads it, writes all of it, or reads and changes part of it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Access {
    Read,
    Write,
    ReadWrite,
}

impl Access {
    fn reads(self) -> bool {
        self != Access::Write
    }
    fn writes(self) -> bool {
        self != Access::Read
    }
}

/// How long a slot's values live (the module notes).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Kind {
    Persistent,
    Window,
}

/// The tier below the card, where a buffer waits while its box is off the card: pinned host memory. A third tier
/// (NVMe files for the coarsest levels) would be another variant with the same operations.
///
/// Copies between the card and pinned memory are asynchronous: they return before the bytes have moved. The stream
/// orders them against the kernels, but the host must synchronize before it reads or writes a home itself
/// ([`Slot::read`], [`Slot::write`]) and before a home is freed (the trees synchronize in `upload_from` and on drop).
pub(crate) enum Home {
    Ram(Pinned),
}

impl Home {
    fn new(gpu: &Gpu, len: usize) -> Result<Self, String> {
        Ok(Home::Ram(Pinned::new(gpu, len)?))
    }
    fn values(&self) -> &[f64] {
        match self {
            Home::Ram(p) => p.as_ref(),
        }
    }
    fn values_mut(&mut self) -> &mut [f64] {
        match self {
            Home::Ram(p) => p.as_mut(),
        }
    }
    /// The buffer's values into this home.
    fn store(&mut self, gpu: &Gpu, buf: &CudaSlice<f64>) -> Result<(), String> {
        gpu.stream.memcpy_dtoh(buf, self.values_mut()).map_err(err)
    }
    /// This home's values onto the card.
    fn load(&self, gpu: &Gpu, buf: &mut CudaSlice<f64>) -> Result<(), String> {
        gpu.stream.memcpy_htod(self.values(), buf).map_err(err)
    }
}

/// One buffer of a box: its length, how long its values live, and where they are.
pub(crate) struct Slot {
    pub len: usize,
    pub kind: Kind,
    home: Option<Home>,
    /// The box's field holds a buffer on the card (otherwise a placeholder of one value).
    pub on_device: bool,
    /// The values mean something (written since their life last ended).
    live: bool,
    /// The home holds the current values.
    host_valid: bool,
}

impl Slot {
    /// A slot of `len` values whose buffer is on the card (in-core, and every slot when it is made).
    pub fn on_card(len: usize, kind: Kind) -> Self {
        Self { len, kind, home: None, on_device: true, live: true, host_valid: false }
    }

    /// The slot's values (field `buf`), from the card or from the host tier.
    pub fn read(&self, gpu: &Gpu, buf: &CudaSlice<f64>) -> Result<Vec<f64>, String> {
        if self.on_device {
            gpu.stream.clone_dtoh(buf).map_err(err)
        } else {
            // a copy into the home may still be in flight (copies to and from pinned memory are asynchronous)
            gpu.stream.synchronize().map_err(err)?;
            Ok(self.home.as_ref().ok_or("a slot off the card without a home")?.values().to_vec())
        }
    }

    /// Part `range` of the slot's values.
    pub fn read_range(&self, gpu: &Gpu, buf: &CudaSlice<f64>, range: std::ops::Range<usize>) -> Result<Vec<f64>, String> {
        if self.on_device {
            gpu.stream.clone_dtoh(&buf.slice(range)).map_err(err)
        } else {
            gpu.stream.synchronize().map_err(err)?;
            Ok(self.home.as_ref().ok_or("a slot off the card without a home")?.values()[range].to_vec())
        }
    }

    /// Replace the slot's values by `data` (on the card, or in the host tier when off it); returns the bytes written
    /// to the host tier.
    pub fn write(&mut self, gpu: &Gpu, buf: &mut CudaSlice<f64>, data: &[f64]) -> Result<u64, String> {
        assert_eq!(data.len(), self.len);
        self.live = true;
        if self.on_device {
            self.host_valid = false;
            gpu.stream.memcpy_htod(data, buf).map_err(err)?;
            return Ok(0);
        }
        if self.home.is_none() {
            self.home = Some(Home::new(gpu, self.len)?);
        }
        // a copy from or into the home may still be in flight: let it finish before the host writes
        gpu.stream.synchronize().map_err(err)?;
        self.home.as_mut().unwrap().values_mut().copy_from_slice(data);
        self.host_valid = true;
        Ok(8 * self.len as u64)
    }

    /// The values' life ends (a time history dropped): nothing to keep, on either tier.
    pub fn forget(&mut self) {
        self.live = false;
        self.host_valid = false;
    }
}

/// What the tiers did: bytes streamed each way, bytes written to the host tier, the card's memory.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct TierStats {
    /// Bytes copied from the host tier onto the card (box states streamed in for their uses).
    pub to_device: u64,
    /// Bytes copied from the card to the host tier (changed box states streamed out).
    pub to_host: u64,
    /// Bytes written into the host tier from the processor (initial data, checkpoints read back, merges).
    pub uploaded: u64,
    /// The pool's peak (buffers lent and kept for reuse) and the limit it keeps to: the budget less the fixed and
    /// shared buffers.
    pub peak: u64,
    pub limit: u64,
    /// New buffers allocated past the limit (zero when the plan's estimate holds).
    pub over: usize,
    /// Buffers freed to stay within the limit.
    pub freed: usize,
}

impl TierStats {
    /// Bytes written to the host tier in all.
    pub fn host_writes(&self) -> u64 {
        self.to_host + self.uploaded
    }
}

/// The tiers of a tree: the plan, the pool of the card's buffers, the statistics.
pub(crate) struct Tiers {
    gpu: Gpu,
    pub plan: Plan,
    free: Vec<CudaSlice<f64>>,
    free_bytes: u64,
    lent_bytes: u64,
    pub stats: TierStats,
}

impl Tiers {
    /// Tiers on `gpu` for `plan`; `fixed` bytes (buffers that stay whatever the plan, shared work arrays) are kept out
    /// of the pool's limit.
    pub fn new(gpu: &Gpu, plan: Plan, fixed: u64) -> Self {
        let limit = plan.budget.saturating_sub(fixed);
        Self { gpu: Gpu { ctx: gpu.ctx.clone(), stream: gpu.stream.clone() }, plan, free: Vec::new(), free_bytes: 0, lent_bytes: 0, stats: TierStats { limit, ..Default::default() } }
    }

    /// Replace the plan (a new layout); the limit follows it.
    pub fn replan(&mut self, plan: Plan, fixed: u64) {
        self.stats.limit = plan.budget.saturating_sub(fixed);
        self.plan = plan;
    }

    pub fn resident(&self, l: usize, i: usize) -> bool {
        self.plan.resident[l][i]
    }

    fn note_peak(&mut self) {
        self.stats.peak = self.stats.peak.max(self.lent_bytes + self.free_bytes);
    }

    /// A buffer of `len` values from the pool (its values are whatever its last user left), or a new one; buffers
    /// kept for reuse are freed first when a new one would pass the limit.
    pub fn take(&mut self, len: usize) -> Result<CudaSlice<f64>, String> {
        let bytes = 8 * len as u64;
        if let Some(k) = self.free.iter().position(|b| b.len() == len) {
            #[allow(unused_mut)]
            let mut b = self.free.swap_remove(k);
            self.free_bytes -= bytes;
            self.lent_bytes += bytes;
            #[cfg(all(feature = "emulate", not(feature = "hip")))]
            crate::emulate::poison(&mut b);
            return Ok(b);
        }
        self.trim(bytes);
        if self.lent_bytes + bytes > self.stats.limit {
            self.stats.over += 1;
        }
        #[allow(unused_mut)]
        let mut b = self.gpu.stream.alloc_zeros::<f64>(len).map_err(|e| format!("the card's memory (out-of-core pool): {e:?}"))?;
        // a buffer from the pool holds undefined values (in emulation NaN, so that a read of them shows)
        #[cfg(all(feature = "emulate", not(feature = "hip")))]
        crate::emulate::poison(&mut b);
        self.lent_bytes += bytes;
        self.note_peak();
        Ok(b)
    }

    /// Give a buffer back to the pool.
    pub fn give(&mut self, b: CudaSlice<f64>) {
        let bytes = 8 * b.len() as u64;
        self.lent_bytes -= bytes;
        self.free_bytes += bytes;
        self.free.push(b);
    }

    /// Count a buffer allocated outside the pool (a box's own, when it is made) as lent.
    pub fn adopt(&mut self, len: usize) {
        self.lent_bytes += 8 * len as u64;
        self.note_peak();
    }

    /// Free buffers kept for reuse until `extra` more bytes fit the limit (the largest first).
    pub fn trim(&mut self, extra: u64) {
        if self.lent_bytes + self.free_bytes + extra <= self.stats.limit {
            return;
        }
        self.free.sort_by_key(|b| b.len());
        while self.lent_bytes + self.free_bytes + extra > self.stats.limit {
            let Some(b) = self.free.pop() else { break };
            self.free_bytes -= 8 * b.len() as u64;
            self.stats.freed += 1;
            drop(b);
        }
    }

    /// A placeholder for a field whose buffer is off the card (one value).
    pub fn placeholder(&mut self) -> Result<CudaSlice<f64>, String> {
        self.take(1)
    }

    /// Bring slot `slot` (field `field`) onto the card for `access`: a buffer from the pool, filled from the host tier
    /// when the access reads values that are there.
    pub fn bring(&mut self, field: &mut CudaSlice<f64>, slot: &mut Slot, access: Access) -> Result<(), String> {
        if slot.len == 0 {
            return Ok(());
        }
        if !slot.on_device {
            let mut b = self.take(slot.len)?;
            if access.reads() && slot.live {
                let home = slot.home.as_ref().ok_or("a live slot off the card without a home")?;
                debug_assert!(slot.host_valid);
                home.load(&self.gpu, &mut b)?;
                self.stats.to_device += 8 * slot.len as u64;
            }
            let ph = std::mem::replace(field, b);
            self.give(ph);
            slot.on_device = true;
        }
        if access.writes() {
            slot.live = true;
            slot.host_valid = false;
        }
        Ok(())
    }

    /// After an operation on a box off the card (`resident` false): the slot's changed values go to the host tier,
    /// and its buffer back to the pool. A box on the card keeps its slots.
    pub fn park(&mut self, field: &mut CudaSlice<f64>, slot: &mut Slot, resident: bool) -> Result<(), String> {
        if resident || !slot.on_device || slot.len == 0 {
            return Ok(());
        }
        if slot.live && !slot.host_valid {
            if slot.home.is_none() {
                slot.home = Some(Home::new(&self.gpu, slot.len)?);
            }
            slot.home.as_mut().unwrap().store(&self.gpu, field)?;
            slot.host_valid = true;
            self.stats.to_host += 8 * slot.len as u64;
        }
        let ph = self.placeholder()?;
        let b = std::mem::replace(field, ph);
        self.give(b);
        slot.on_device = false;
        Ok(())
    }

    /// The end of the slot's values' life (a window closes, a time history is dropped, values about to be replaced):
    /// nothing is written back; its buffer goes back to the pool unless it is a persistent slot of a box on the card.
    pub fn discard(&mut self, field: &mut CudaSlice<f64>, slot: &mut Slot, resident: bool) -> Result<(), String> {
        slot.forget();
        if !slot.on_device || slot.len == 0 || (resident && slot.kind == Kind::Persistent) {
            return Ok(());
        }
        let ph = self.placeholder()?;
        let b = std::mem::replace(field, ph);
        self.give(b);
        slot.on_device = false;
        Ok(())
    }

    /// An Option field's buffer lent for a step (the Runge–Kutta work arrays of [`crate::GpuZ4c`]).
    pub fn lend_into(&mut self, field: &mut Option<CudaSlice<f64>>, len: usize) -> Result<(), String> {
        if let Some(old) = field.replace(self.take(len)?) {
            self.give(old);
        }
        Ok(())
    }

    /// A field's buffer lent for a step, its placeholder given back.
    pub fn lend(&mut self, field: &mut CudaSlice<f64>, len: usize) -> Result<(), String> {
        let b = self.take(len)?;
        let ph = std::mem::replace(field, b);
        self.give(ph);
        Ok(())
    }

    /// A lent buffer back to the pool, a placeholder in its place.
    pub fn take_back(&mut self, field: &mut CudaSlice<f64>) -> Result<(), String> {
        let ph = self.placeholder()?;
        let b = std::mem::replace(field, ph);
        self.give(b);
        Ok(())
    }

    /// A lent Option buffer back to the pool.
    pub fn take_back_opt(&mut self, field: &mut Option<CudaSlice<f64>>) {
        if let Some(b) = field.take() {
            self.give(b);
        }
    }
}

/// The tiers for a tree with these boxes on `gpu`, or None when it stays in-core (out-of-core off, or the tree fits).
pub(crate) fn decide(gpu: &Gpu, mem: &GpuMemory, boxes: &[Vec<BoxBytes>], shared: u64) -> Result<Option<Tiers>, String> {
    if !mem.out_of_core {
        return Ok(None);
    }
    let free = if mem.budget.is_some() { 0 } else { gpu.ctx.mem_get_info().map_err(err)?.0 as u64 };
    let fixed = fixed_bytes(boxes, shared);
    Ok(mem.decide(boxes, shared, free).map(|p| Tiers::new(gpu, p, fixed)))
}

/// The fixed bytes of a plan's boxes and the shared work arrays (kept out of the pool's limit).
pub(crate) fn fixed_bytes(boxes: &[Vec<BoxBytes>], shared: u64) -> u64 {
    shared + boxes.iter().flatten().map(|b| b.fixed).sum::<u64>()
}

/// For tests: a budget with some boxes on the card and some in host memory (the largest such, scanning down from the
/// need with every box on the card), and the least budget (every box in host memory).
#[cfg(test)]
pub(crate) fn test_budgets(boxes: &[Vec<BoxBytes>], shared: u64) -> (u64, u64) {
    use numerical_relativity::residency::{least_budget, plan};
    let least = least_budget(boxes, shared);
    let full = plan(boxes, shared, u64::MAX).device_bytes;
    let total = boxes.iter().flatten().count();
    let on = |b: u64| plan(boxes, shared, b).resident.iter().flatten().filter(|&&r| r).count();
    let mixed = (1..400u64).map(|k| full - (full - least) * k / 400).find(|&b| (1..total).contains(&on(b))).expect("no budget with some boxes on the card");
    (least, mixed)
}
