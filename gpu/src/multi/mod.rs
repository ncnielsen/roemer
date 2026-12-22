//! One run on several cards (in development; `plan_multi_gpu.md`). A box is cut into blocks ([`cuts`]), each on one card,
//! and the blocks exchange a halo of three points before every stage. The result is computationally equivalent
//! (identical to the last bit) to one card's, whatever the cuts and the assignment: every point is computed once, by its
//! owner, with the one-card arithmetic on the same inputs (`block.cu`), and halos are copies.
//!
//! Now: [`BlockedZ4c`], one uniform Z4c grid with its outer boundary.

pub mod cuts;
#[cfg(test)]
mod tests;

use crate::device::{self, CudaEvent, CudaFunction, CudaSlice, LaunchConfig, PushKernelArg};
use crate::{blocks, builtin_gpu_matter, default_z4c_source, gauge_flags, kernel_numbers, newrad_weights, z4c_source, Gpu, RkStage, BAND};
use cuts::{Brick, Cuts, Exchange, Slots};
use numerical_relativity::spacetime::z4c::Z4cParams;
use numerical_relativity::spacetime::z4c_grid::Z4cGrid;

fn err(e: device::DriverError) -> String {
    format!("{e:?}")
}

/// One card and its kernels.
struct Card {
    gpu: Gpu,
    stage: CudaFunction,
    pack: CudaFunction,
    unpack: CudaFunction,
}

/// The halo mail of every card (its slots: [`Exchange`]).
#[derive(Default)]
struct Mail {
    outgoing: Vec<CudaSlice<f64>>,
    incoming: Vec<CudaSlice<f64>>,
    /// Per card, the other cards' copies out of its outgoing mail: done before it is written again.
    collected: Vec<Vec<CudaEvent>>,
}

/// Points of a block's storage and their slots in the card's mail, on the card.
struct MailList {
    at: CudaSlice<i32>,
    slot: CudaSlice<i32>,
    points: usize,
}

impl MailList {
    fn new(gpu: &Gpu, s: &Slots) -> Result<Option<Self>, String> {
        if s.at.is_empty() {
            return Ok(None);
        }
        let up = |v: &Vec<i32>| gpu.stream.clone_htod(v).map_err(err);
        Ok(Some(Self { at: up(&s.at)?, slot: up(&s.slot)?, points: s.at.len() }))
    }

    /// Launch `f` (`block_pack` or `block_unpack`): these points of `from` into `to`; the block stores `stored` points.
    fn launch(&self, gpu: &Gpu, f: &CudaFunction, to: &mut CudaSlice<f64>, from: &CudaSlice<f64>, stored: usize, nf: usize) -> Result<(), String> {
        let (npts, m, nfi) = (stored as i64, self.points as i32, nf as i32);
        let mut k = gpu.stream.launch_builder(f);
        k.arg(to).arg(from).arg(&self.at).arg(&self.slot).arg(&npts).arg(&m).arg(&nfi);
        unsafe { k.launch(blocks(self.points * nf)) }.map(|_| ()).map_err(err)
    }
}

/// One block on its card. The states have the stored brick's size (field-major).
struct Block {
    card: usize,
    own: Brick,
    stored: Brick,
    /// The state (its halo is valid between stages), the next stage, the state at the step's start and the sum of
    /// the right-hand sides, as in `GpuZ4c::rk4_stage`.
    u: CudaSlice<f64>,
    r: CudaSlice<f64>,
    y0: CudaSlice<f64>,
    acc: CudaSlice<f64>,
    /// NewRad weights of the own points (one value without NewRad).
    w: CudaSlice<f64>,
    pack: Option<MailList>,
    unpack: Option<MailList>,
}

/// What a test leaves out of every exchange, to see that it is noticed.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
#[cfg_attr(not(test), allow(dead_code))]
enum LeftOut {
    Nothing,
    /// The first message between two cards.
    Message,
    /// The copies' wait for the kernels that fill the mail.
    PackEvent,
    /// The next filling's wait for the copies.
    CopyEvent,
}

/// A uniform Z4c grid (with its matter and outer boundary) in blocks on several cards, stepping as `GpuZ4c::step_rk4`.
pub struct BlockedZ4c {
    n: usize,
    h: f64,
    nf: usize,
    newrad: bool,
    cards: Vec<Card>,
    blocks: Vec<Block>,
    exchange: Exchange,
    mail: Mail,
    left_out: LeftOut,
}

impl BlockedZ4c {
    /// `grid` cut by `cuts`, block b (in the order of [`Cuts::blocks`]) on `cards[card_of[b]]`.
    pub fn new(grid: &Z4cGrid, cuts: &Cuts, cards: Vec<Gpu>, card_of: &[usize]) -> Result<Self, String> {
        let (n, h) = (grid.n(), grid.h());
        let nf = grid.raw().len() / n.pow(3);
        let own = cuts.blocks();
        if card_of.len() != own.len() || card_of.iter().any(|&c| c >= cards.len()) {
            return Err(format!("{} blocks on {} cards: the assignment {card_of:?} does not fit", own.len(), cards.len()));
        }
        let exchange = Exchange::new(cuts, card_of, cards.len());
        let matter = match grid.matter().and_then(builtin_gpu_matter) {
            Some(m) => z4c_source(&m.cuda_source(), m.field_names().len()),
            None => default_z4c_source(),
        };
        let src = format!("#define Z4C_BLOCKS\n{matter}\n{}", include_str!("block.cu"));
        let weights = grid.radpower().map(|pw| newrad_weights(n, h, pw));
        let make_card = |gpu: Gpu| -> Result<Card, String> {
            let f = gpu.load(&src, &["z4c_rk4_block", "block_pack", "block_unpack"])?;
            Ok(Card { stage: f[0].clone(), pack: f[1].clone(), unpack: f[2].clone(), gpu })
        };
        let cards = cards.into_iter().map(make_card).collect::<Result<Vec<_>, _>>()?;
        let mut mail = Mail::default();
        for (c, card) in cards.iter().enumerate() {
            let slots = |k: usize| card.gpu.stream.alloc_zeros::<f64>((k * nf).max(1)).map_err(err);
            mail.outgoing.push(slots(exchange.outgoing[c])?);
            mail.incoming.push(slots(exchange.incoming[c])?);
            mail.collected.push(Vec::new());
        }
        let make_block = |(b, own): (usize, Brick)| -> Result<Block, String> {
            let (gpu, stored) = (&cards[card_of[b]].gpu, cuts.stored(&own));
            let len = nf * stored.points();
            let zeros = || gpu.stream.alloc_zeros::<f64>(len).map_err(err);
            let w: Vec<f64> = match &weights {
                Some(w) => own.iter().map(|i| w[(i[0] * n + i[1]) * n + i[2]]).collect(),
                None => vec![0.0],
            };
            Ok(Block {
                card: card_of[b],
                own,
                stored,
                u: gpu.stream.clone_htod(&block_state(grid.raw(), n, nf, &own, &stored)).map_err(err)?,
                r: zeros()?,
                y0: zeros()?,
                acc: zeros()?,
                w: gpu.stream.clone_htod(&w).map_err(err)?,
                pack: MailList::new(gpu, &exchange.pack[b])?,
                unpack: MailList::new(gpu, &exchange.unpack[b])?,
            })
        };
        let blocks = own.into_iter().enumerate().map(make_block).collect::<Result<Vec<_>, _>>()?;
        Ok(Self { n, h, nf, newrad: weights.is_some(), cards, blocks, exchange, mail, left_out: LeftOut::Nothing })
    }

    /// One classical RK4 step, the stages of `GpuZ4c::step_rk4`.
    pub fn step_rk4(&mut self, dt: f64, p: &Z4cParams, eps_ko: f64) -> Result<(), String> {
        use RkStage::{First, Last, Middle};
        for (stage, c_out, c_acc) in [(First, 0.5 * dt, 0.0), (Middle, 0.5 * dt, 2.0), (Middle, dt, 2.0), (Last, dt / 6.0, 1.0)] {
            self.exchange_halos()?;
            for b in 0..self.blocks.len() {
                self.stage(b, stage, c_out, c_acc, p, eps_ko)?;
            }
        }
        Ok(())
    }

    /// One fused stage of block b, with the buffer swaps of `GpuZ4c::rk4_stage`.
    fn stage(&mut self, b: usize, stage: RkStage, c_out: f64, c_acc: f64, p: &Z4cParams, eps_ko: f64) -> Result<(), String> {
        let b = &mut self.blocks[b];
        let card = &self.cards[b.card];
        let ints = |v: [usize; 3]| v.map(|x| x as i32);
        let place = [ints(b.stored.lo), ints(b.stored.size()), ints(b.own.lo), ints(b.own.size())];
        let (n, band, nf) = (self.n as i32, BAND as i32, self.nf as i32);
        let (flags, kn, newrad, st) = (gauge_flags(p), kernel_numbers(p), self.newrad as i32, stage as i32);
        // only own points are written: an emulated halo that is read before the next exchange is NaN
        #[cfg(all(feature = "emulate", not(feature = "hip")))]
        card.gpu.stream.poison(&mut b.r);
        let y = if stage == RkStage::First { &b.u } else { &b.y0 };
        let mut k = card.gpu.stream.launch_builder(&card.stage);
        k.arg(&b.u).arg(y).arg(&mut b.r).arg(&mut b.acc).arg(&b.w);
        for v in place.iter().flatten() {
            k.arg(v);
        }
        k.arg(&n).arg(&band).arg(&nf).arg(&self.h).arg(&eps_ko);
        k.arg(&kn[0]).arg(&kn[1]).arg(&kn[2]).arg(&kn[3]);
        k.arg(&flags[0]).arg(&flags[1]).arg(&flags[2]).arg(&newrad);
        k.arg(&st).arg(&c_out).arg(&c_acc);
        let cfg = LaunchConfig { grid_dim: (b.own.points().div_ceil(128) as u32, 1, 1), block_dim: (128, 1, 1), shared_mem_bytes: 0 };
        unsafe { k.launch(cfg) }.map_err(err)?;
        drop(k);
        if stage == RkStage::First {
            std::mem::swap(&mut b.u, &mut b.y0);
        }
        std::mem::swap(&mut b.u, &mut b.r);
        Ok(())
    }

    /// Fill every halo from its owners: pack, one copy per pair of cards, unpack. Nothing waits on the processor:
    /// events order the cards' streams.
    fn exchange_halos(&mut self) -> Result<(), String> {
        let Self { nf, cards, blocks, mail, left_out, .. } = self;
        for (card, collected) in cards.iter().zip(&mut mail.collected) {
            for copied in collected.drain(..).filter(|_| *left_out != LeftOut::CopyEvent) {
                card.gpu.stream.wait(&copied).map_err(err)?;
            }
        }
        for b in blocks.iter() {
            if let Some(list) = &b.pack {
                let c = &cards[b.card];
                list.launch(&c.gpu, &c.pack, &mut mail.outgoing[b.card], &b.u, b.stored.points(), *nf)?;
            }
        }
        let packed = cards.iter().map(|c| c.gpu.stream.record_event(None).map_err(err)).collect::<Result<Vec<_>, _>>()?;
        let mut skip = *left_out == LeftOut::Message;
        for m in &self.exchange.messages {
            let between = m.from != m.to;
            if between && std::mem::take(&mut skip) {
                continue;
            }
            let to = &cards[m.to].gpu.stream;
            if between && *left_out != LeftOut::PackEvent {
                to.wait(&packed[m.from]).map_err(err)?;
            }
            let slots = |first: usize| first * *nf..(first + m.points) * *nf;
            to.memcpy_dtod(&mail.outgoing[m.from].slice(slots(m.from_slot)), &mut mail.incoming[m.to].slice_mut(slots(m.to_slot))).map_err(err)?;
            if between {
                mail.collected[m.from].push(to.record_event(None).map_err(err)?);
            }
        }
        for b in blocks.iter_mut() {
            if let Some(list) = &b.unpack {
                let c = &cards[b.card];
                list.launch(&c.gpu, &c.unpack, &mut b.u, &mail.incoming[b.card], b.stored.points(), *nf)?;
            }
        }
        Ok(())
    }

    /// Wait until every card has finished.
    pub fn synchronize(&self) -> Result<(), String> {
        self.cards.iter().try_for_each(|c| c.gpu.stream.synchronize().map_err(err))
    }

    /// The state, point-major as `Z4cGrid::raw`, from the blocks' own points.
    pub fn download_state(&self, out: &mut [f64]) -> Result<(), String> {
        for b in &self.blocks {
            let v = self.cards[b.card].gpu.stream.clone_dtoh(&b.u).map_err(err)?;
            let npts = b.stored.points();
            for i in b.own.iter() {
                let (p, q) = ((i[0] * self.n + i[1]) * self.n + i[2], b.stored.index(i));
                for f in 0..self.nf {
                    out[p * self.nf + f] = v[f * npts + q];
                }
            }
        }
        Ok(())
    }
}

impl Drop for BlockedZ4c {
    /// A card may still be copying from another card's mail.
    fn drop(&mut self) {
        let _ = self.synchronize();
    }
}

/// The state of a block from the grid's (point-major, n points per side): field-major on the stored brick, its halo NaN
/// until the first exchange.
fn block_state(raw: &[f64], n: usize, nf: usize, own: &Brick, stored: &Brick) -> Vec<f64> {
    let npts = stored.points();
    let mut v = vec![f64::NAN; nf * npts];
    for i in own.iter() {
        let (p, q) = ((i[0] * n + i[1]) * n + i[2], stored.index(i));
        for f in 0..nf {
            v[f * npts + q] = raw[p * nf + f];
        }
    }
    v
}
