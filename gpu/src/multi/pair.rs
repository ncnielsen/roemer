//! One run on two computers (`plan_multi_gpu.md`, 4k): a tree of boxes, a cosmological run's periodic box or stars of fluid
//! (`plan_stars_many_gpus.md`, 18 and 19). The first has the run file, the state and the disk; it cuts the boxes, and
//! before each call of the stepper sends the second an [`Order`]. Both then walk through the same levels and stages, each
//! issuing its own cards' work, so either knows which message must come next. The second ([`assist`]) keeps no fields, only the
//! plan, its cards' blocks and the link's buffers.

use super::cuts::Cuts;
use super::layout::{BoxAt, LevelPlan, Options};
use super::here::Here;
use super::link::{Kind, Link, Patience, Tag, What};
use super::machine::Layer;
use super::measure::Work;
use super::periodic::{self, Background, BlockedPeriodic, Timed};
use super::room::Free;
use super::route::Mail;
use super::stage::Equations;
use super::star::{self, BlockedFluidTree, Given, Problem};
use super::tree::{BlockedTree, Shape, Stencil};
use super::Card;
use crate::device::CudaSlice;
use crate::{default_z4c_source, kernel_numbers, written_source, Gpu};
use roemer_core::fields::complex_scalar::Potential;
use roemer_core::hydro::fluid_cells::Coupling;
use roemer_core::hydro::fluid_tree::FluidTree;
use roemer_core::mesh::join::{Edges, JoinOrder};
use roemer_core::mesh::refinement_tree::BoxMove;
use roemer_core::mesh::refinement_tree::RefinedTree;
use roemer_core::run::cards::Cards;
use roemer_core::run::registry::Registry;
use roemer_core::run::runfile::RunFile;
use roemer_core::spacetime::card::Written;
use roemer_core::spacetime::cosmology::{CosmoEvolver, COSMO_FIELDS};
use roemer_core::spacetime::z4c::{DissipationWeight, DriverCoefficient, Formulation, Lapse, RicciGamma, Shift, Z4cParams, Z4C_FIELDS};
use std::io::ErrorKind;
use std::net::{IpAddr, SocketAddr, TcpListener, TcpStream, ToSocketAddrs};
use std::ops::Range;
use std::sync::LazyLock;
use std::time::{Duration, Instant};

/// What the second computer does next, beside the first.
#[derive(Clone, Debug)]
pub(super) enum Order {
    /// Replace everything by these boxes; the values follow.
    Build(Shape),
    Step { dt: f64, equations: Equations },
    /// A step of a periodic box, with what the expansion gives each stage.
    StepOfUniverse { dt: f64, equations: Equations, stages: [Background; 4] },
    Move { shifts: Vec<BoxMove>, origins: Vec<Vec<[f64; 3]>> },
    /// Send these fields of a box.
    Give { level: usize, bx: usize, old: bool, fields: Range<usize> },
    /// Send the shift at these stencils.
    Shift(Vec<Stencil>),
    StepOfStars { dt: f64 },
    /// A star's hydro-excision (lapse, radius, centre) and strong-field limit.
    Excision([f64; 6]),
    /// Keep so many copies of a star's finest boxes.
    Ring(usize),
    /// Send this of a star's state.
    GiveStars(Given),
    End,
}

/// Numbers and words as bytes, little-endian.
#[derive(Default)]
pub(super) struct Writer(Vec<u8>);

impl Writer {
    #[cfg(test)]
    pub fn bytes(self) -> Vec<u8> {
        self.0
    }

    pub fn int(&mut self, v: usize) -> &mut Self {
        self.0.extend((v as u64).to_le_bytes());
        self
    }

    pub fn real(&mut self, v: f64) -> &mut Self {
        self.int(v.to_bits() as usize)
    }

    fn text(&mut self, v: &str) -> &mut Self {
        self.int(v.len()).0.extend(v.as_bytes());
        self
    }

    pub fn list<T>(&mut self, all: &[T], each: impl Fn(&mut Self, &T)) -> &mut Self {
        self.int(all.len());
        all.iter().for_each(|v| each(self, v));
        self
    }
}

pub(super) struct Reader<'a>(&'a [u8]);

impl<'a> Reader<'a> {
    #[cfg(test)]
    pub fn new(bytes: &'a [u8]) -> Self {
        Self(bytes)
    }

    fn next(&mut self, n: usize) -> Result<&[u8], String> {
        let (now, rest) = self.0.split_at_checked(n).ok_or("an order that ends too early")?;
        self.0 = rest;
        Ok(now)
    }

    pub fn int(&mut self) -> Result<usize, String> {
        Ok(u64::from_le_bytes(self.next(8)?.try_into().expect("8 bytes")) as usize)
    }

    pub fn real(&mut self) -> Result<f64, String> {
        self.int().map(|v| f64::from_bits(v as u64))
    }

    fn text(&mut self) -> Result<String, String> {
        let n = self.int()?;
        Ok(String::from_utf8_lossy(self.next(n)?).into_owned())
    }

    pub fn list<T>(&mut self, each: impl Fn(&mut Self) -> Result<T, String>) -> Result<Vec<T>, String> {
        (0..self.int()?).map(|_| each(self)).collect()
    }

    fn three<T: Copy + Default>(&mut self, each: impl Fn(&mut Self) -> Result<T, String>) -> Result<[T; 3], String> {
        let mut v = [T::default(); 3];
        for v in &mut v {
            *v = each(self)?;
        }
        Ok(v)
    }
}

fn write_plan(w: &mut Writer, p: &LevelPlan) {
    w.list(&p.boxes, |w, b| {
        w.int(b.n).real(b.h).int(b.parent).int(b.join.points()).int(b.edges.uncopied).int(b.edges.refill as usize);
        b.origin.iter().for_each(|v| _ = w.real(*v));
    });
    w.list(p.cuts(), |w, c| c.starts().iter().for_each(|axis| _ = w.list(axis, |w, v| _ = w.int(*v))));
    w.list(&p.cards(), |w, c| _ = w.int(*c)).int(p.in_pieces as usize);
}

fn read_edges(r: &mut Reader) -> Result<Edges, String> {
    let mut edges = Edges::default();
    (edges.uncopied, edges.refill) = (r.int()?, r.int()? != 0);
    Ok(edges)
}

fn read_plan(r: &mut Reader) -> Result<LevelPlan, String> {
    let boxes = r.list(|r| Ok(BoxAt { n: r.int()?, h: r.real()?, parent: r.int()?, join: JoinOrder::of(r.int()?).ok_or("a box joined in an unknown order")?, edges: read_edges(r)?, origin: r.three(|r| r.real())? }))?;
    let cuts = r.list(|r| Ok(Cuts::at([r.list(|r| r.int())?, r.list(|r| r.int())?, r.list(|r| r.int())?])))?;
    let cards = r.list(|r| r.int())?;
    if cuts.len() != boxes.len() || cards.len() != cuts.iter().map(Cuts::count).sum::<usize>() {
        return Err("a plan whose blocks do not fit its boxes".into());
    }
    let mut plan = LevelPlan::on_cards(boxes, cuts, |_| cards);
    plan.in_pieces = r.int()? != 0;
    Ok(plan)
}

const FORMULATIONS: [Formulation; 4] = [Formulation::Z4c, Formulation::Ccz4, Formulation::Z4cc, Formulation::Bssn];
const LAPSES: [Lapse; 3] = [Lapse::OnePlusLog, Lapse::Harmonic, Lapse::Frozen];
const WEIGHTS: [DissipationWeight; 2] = [DissipationWeight::One, DissipationWeight::SqrtChi];
const RICCI_GAMMAS: [RicciGamma; 2] = [RicciGamma::Evolved, RicciGamma::FromMetric];
/// With this η.
fn shifts(eta: f64) -> [Shift; 4] {
    let driver = |coefficient| Shift::GammaDriver { eta, coefficient };
    [driver(DriverCoefficient::ThreeQuarters), driver(DriverCoefficient::One), Shift::Harmonic, Shift::Frozen]
}

fn write_equations(w: &mut Writer, e: &Equations) {
    fn place<T: PartialEq>(all: &[T], one: &T) -> usize {
        all.iter().position(|v| v == one).expect("every option is in its list")
    }
    let p = &e.params;
    w.int(place(&FORMULATIONS, &p.formulation)).int(place(&LAPSES, &p.gauge.lapse)).int(place(&shifts(p.eta_or_default()), &p.gauge.shift));
    w.int(p.damping.divide_by_lapse as usize).int(place(&WEIGHTS, &p.dissipation_weight)).int(place(&RICCI_GAMMAS, &p.ricci_gamma)).int(p.impose_algebraic_constraints as usize);
    kernel_numbers(p).iter().for_each(|v| _ = w.real(*v));
    w.real(p.damping.kappa3).real(e.eps_ko);
}

fn read_equations(r: &mut Reader) -> Result<Equations, String> {
    fn of<T: Copy>(all: &[T], k: usize) -> Result<T, String> {
        all.get(k).copied().ok_or("equations with an unknown option".into())
    }
    let (formulation, lapse, shift) = (of(&FORMULATIONS, r.int()?)?, of(&LAPSES, r.int()?)?, r.int()?);
    let (by_lapse, weight, ricci, impose) = (r.int()? != 0, of(&WEIGHTS, r.int()?)?, of(&RICCI_GAMMAS, r.int()?)?, r.int()? != 0);
    let [ko_shift, kappa1, kappa2, eta, kappa3] = [r.real()?, r.real()?, r.real()?, r.real()?, r.real()?];
    let params = Z4cParams::default()
        .with_formulation(formulation)
        .with_lapse(lapse)
        .with_shift(of(&shifts(eta), shift)?)
        .with_damping(kappa1, kappa2)
        .with_damping_divided_by_lapse(by_lapse)
        .with_kappa3(kappa3)
        .with_dissipation_weight(weight)
        .with_ricci_gamma(ricci)
        .with_ko_shift_weight(ko_shift)
        .with_impose_algebraic_constraints(impose);
    Ok(Equations::new(&params, r.real()?))
}

impl Order {
    pub fn encode(&self) -> Vec<u8> {
        let mut w = Writer::default();
        match self {
            Order::Build(s) => {
                w.int(0).real(s.t).list(&s.plans, write_plan);
                w.list(&s.has_older, |w, l| _ = w.list(l, |w, v| _ = w.int(*v as usize)));
            }
            Order::Step { dt, equations: e } => {
                w.int(1).real(*dt);
                write_equations(&mut w, e);
            }
            Order::Move { shifts, origins } => {
                w.int(2).list(shifts, |w, s| {
                    w.int(s.level).int(s.index);
                    s.cells.iter().for_each(|v| _ = w.int(*v as usize));
                });
                w.list(origins, |w, l| _ = w.list(l, |w, x| x.iter().for_each(|v| _ = w.real(*v))));
            }
            Order::Give { level, bx, old, fields } => _ = w.int(3).int(*level).int(*bx).int(*old as usize).int(fields.start).int(fields.end),
            Order::Shift(all) => {
                w.int(4).list(all, |w, (l, i, lo)| {
                    w.int(*l).int(*i);
                    lo.iter().for_each(|v| _ = w.int(*v));
                });
            }
            Order::End => _ = w.int(5),
            Order::StepOfUniverse { dt, equations: e, stages } => {
                w.int(6).real(*dt);
                write_equations(&mut w, e);
                stages.iter().flat_map(|b| b.lapse.into_iter().chain([b.floor])).for_each(|v| _ = w.real(v));
            }
            Order::StepOfStars { dt } => _ = w.int(7).real(*dt),
            Order::Excision(v) => {
                w.int(8);
                v.iter().for_each(|v| _ = w.real(*v));
            }
            Order::Ring(depth) => _ = w.int(9).int(*depth),
            Order::GiveStars(what) => _ = w.int(10).int(*what as usize),
        }
        w.0
    }

    fn decode(bytes: &[u8]) -> Result<Self, String> {
        let r = &mut Reader(bytes);
        let order = match r.int()? {
            0 => Order::Build(Shape { t: r.real()?, plans: r.list(read_plan)?, has_older: r.list(|r| r.list(|r| Ok(r.int()? != 0)))? }),
            1 => Order::Step { dt: r.real()?, equations: read_equations(r)? },
            2 => Order::Move { shifts: r.list(|r| Ok(BoxMove { level: r.int()?, index: r.int()?, cells: r.three(|r| Ok(r.int()? as i64))? }))?, origins: r.list(|r| r.list(|r| r.three(|r| r.real())))? },
            3 => Order::Give { level: r.int()?, bx: r.int()?, old: r.int()? != 0, fields: r.int()?..r.int()? },
            4 => Order::Shift(r.list(|r| Ok((r.int()?, r.int()?, r.three(|r| r.int())?)))?),
            5 => Order::End,
            6 => {
                let (dt, equations, mut stages) = (r.real()?, read_equations(r)?, [Background::default(); 4]);
                for b in &mut stages {
                    *b = Background { lapse: r.three(|r| r.real())?, floor: r.real()? };
                }
                Order::StepOfUniverse { dt, equations, stages }
            }
            7 => Order::StepOfStars { dt: r.real()? },
            8 => {
                let mut v = [0.0; 6];
                for v in &mut v {
                    *v = r.real()?;
                }
                Order::Excision(v)
            }
            9 => Order::Ring(r.int()?),
            10 => Order::GiveStars(*Given::ALL.get(r.int()?).ok_or("an order for an unknown part of a star")?),
            k => return Err(format!("an order of the unknown kind {k}")),
        };
        if r.0.is_empty() { Ok(order) } else { Err("an order with something after its end".into()) }
    }
}

/// A card of the other computer.
pub(super) struct Theirs {
    pub number: usize,
    pub name: String,
}

pub(super) const NOT_FOR_THIS_RUN: &str = "an order for another kind of run";

/// The kernels of the spacetime that a run on two computers can use: of trees, of a periodic box ([`PERIODIC`]) and of stars ([`STARS`]);
/// both have the same ([`greet`]). With the name of their stage and the fields it can have. Boxes with another field than Maxwell's have
/// kernels of their own ([`source_of`]).
fn sources() -> [(String, &'static str, [usize; 2]); 3] {
    [
        (default_z4c_source(), "z4c_rk4_block", [Z4C_FIELDS, Z4C_FIELDS + 6]),
        (periodic::kernels_source(), "cosmo_block_stage", [Z4C_FIELDS, COSMO_FIELDS]),
        (star::z4c_source(), "star_block_stage", [Z4C_FIELDS; 2]),
    ]
}

const BOXES: usize = 0;
const PERIODIC: usize = 1;
const STARS: usize = 2;

/// Number `which` of the [`sources`] and the name of its stage; of boxes, with this matter.
fn source_of(which: usize, matter: Option<&Field>) -> Result<(String, &'static str), String> {
    let (source, name, _) = sources().into_iter().nth(which).ok_or("an invitation to unknown kernels")?;
    match matter {
        None => Ok((source, name)),
        Some(m) if which == BOXES => Ok((written_source(&m.written), name)),
        Some(m) => Err(format!("the matter '{}' in a run that is not one of boxes", m.name)),
    }
}

/// The matter in the boxes of a run: its name, for messages, and its operations with every parameter. They travel to the other computer, which
/// makes its kernels from them: it needs neither the run file nor the program in which a user wrote the model.
#[derive(Clone, Debug, PartialEq)]
pub(super) struct Field {
    pub name: String,
    pub written: Written,
}

impl Field {
    fn write(field: Option<&Self>, w: &mut Writer) {
        w.int(field.is_some() as usize);
        if let Some(f) = field {
            w.text(&f.name).text(&f.written.line());
        }
    }

    /// From [`Self::write`], for a run with `nf` fields per point.
    fn read(r: &mut Reader, nf: usize) -> Result<Option<Self>, String> {
        if r.int()? == 0 {
            return Ok(None);
        }
        let (name, line) = (r.text()?, r.text()?);
        match Written::from_line(&line) {
            Some(written) if Z4C_FIELDS + written.fields() == nf => Ok(Some(Self { name, written })),
            Some(written) => Err(format!("the matter '{name}' of this run has {} fields, but its boxes hold {}", written.fields(), nf.saturating_sub(Z4C_FIELDS))),
            None => Err(format!("only one of the two computers knows the matter '{name}' of this run: install the same Roemer on both")),
        }
    }
}

/// What a run on two computers evolves.
pub(super) enum Evolves<'a> {
    /// Boxes, with matter in them or none; `newrad`: the outer boundary has fall-off weights.
    Boxes { matter: Option<&'a Field>, newrad: bool, equations: Equations },
    /// A periodic box.
    Periodic(Timed),
    /// Stars, and the table of their equation of state.
    Stars { problem: &'a Problem, table: Option<&'a [f64]> },
}

/// Blocks that may be spread over two computers. Each has the whole plan and its own cards' blocks, and both take the same steps; all else
/// is asked of the one with the run.
pub(super) trait Shared {
    fn mail(&self) -> &Mail;
    fn mail_mut(&mut self) -> &mut Mail;
    /// Until every card has finished.
    fn wait(&self) -> Result<(), String>;
    /// This computer's part of what the first one orders.
    fn obey(&mut self, order: Order) -> Result<(), String>;

    /// Tell the other computer, if there is one, to do its part of `order`, then do this one's. If that fails, the other learns why.
    fn both<T>(&mut self, order: impl FnOnce() -> Order, mine: impl FnOnce(&mut Self) -> Result<T, String>) -> Result<T, String>
    where
        Self: Sized,
    {
        if let Some(link) = &self.mail().link {
            link.say(Kind::Command, order().encode())?;
        }
        let done = mine(self);
        self.told(done)
    }

    /// What was `done` here; if it failed, the other computer learns why.
    fn told<T>(&self, done: Result<T, String>) -> Result<T, String>
    where
        Self: Sized,
    {
        if let (Err(e), Some(link)) = (&done, &self.mail().link) {
            link.say_failed(e);
        }
        done
    }

    /// The run is over: a card may still be copying from another card's mail, and the other computer waits for its next order.
    fn part(&self) {
        let _ = self.wait();
        if let Some(link) = &self.mail().link {
            let _ = link.say(Kind::Command, Order::End.encode());
        }
    }
}

/// `len` values in the memory of card `c`: on the computer with the run they are `made`, and sent if the card is the other's; on the other
/// one (nothing `made`) they come over the `link`. None: the card is not this computer's.
pub(super) fn fill(cards: &Here<Card>, link: Option<&Link>, c: usize, tag: Tag, len: usize, what: &str, made: Option<impl FnOnce() -> Vec<f64>>) -> Result<Option<CudaSlice<f64>>, String> {
    let link = || link.expect("a link");
    match (made, cards.has(c)) {
        (Some(make), true) => cards[c].numbers(&make(), what).map(Some),
        (Some(make), false) => link().give_values(tag, &make()).map(|_| None),
        (None, true) => {
            let mut v = cards[c].zeros(len, what)?;
            link().take(tag, &cards[c].gpu.stream, &mut v.as_view_mut())?;
            Ok(Some(v))
        }
        (None, false) => Ok(None),
    }
}

/// FNV-1a: of the kernels' text, to see that both computers have the same.
fn hash(text: &str) -> usize {
    text.bytes().chain(super::BLOCK_SRC.bytes()).chain(crate::refine::REFINE_SRC.bytes()).fold(0xcbf2_9ce4_8422_2325u64, |h, b| (h ^ b as u64).wrapping_mul(0x100_0000_01b3)) as usize
}

/// Of several texts, in this order.
fn hash_all(texts: impl IntoIterator<Item = String>) -> usize {
    texts.into_iter().fold(0, |h, p| h.rotate_left(1) ^ hash(&p))
}

/// Of every kernel this program could use, with the rates printed from the equations for the default options: of boxes in vacuum and with
/// each of the built-in fields, of a periodic box in vacuum and with its fluid, of stars with every kind of matter and either coupling. (Those of a
/// user's own field are compared with the invitation, [`kernels_of`].)
fn all_kernels() -> usize {
    static ALL: LazyLock<usize> = LazyLock::new(|| kernels_in(&texts()));
    *ALL
}

/// The built-in fields beside Maxwell's, with some parameters.
const FIELDS: [Written; 6] = [
    Written::MaxwellCleaning { kappa: 1.0 },
    Written::ScalarField,
    Written::ComplexScalarField(Potential::Mini),
    Written::ComplexScalarField(Potential::SelfInteracting { lambda: 1.0 }),
    Written::ComplexScalarField(Potential::Solitonic { sigma0: 1.0 }),
    Written::ProcaField { mu: 1.0, kappa: 1.0 },
];

/// The programs of [`all_kernels`].
fn texts() -> Vec<String> {
    let Equations { params, eps_ko } = Equations::default();
    let stages = sources().into_iter().flat_map(|(s, name, fields)| fields.into_iter().flat_map(move |nf| crate::stages::programs_of_both(&s, name, &params, eps_ko, nf)));
    let fluids = [Coupling::Mean, Coupling::FourthOrder].into_iter().flat_map(|c| [(false, false), (false, true), (true, false), (true, true)].map(|(field, neutrinos)| star::fluid_program(field, neutrinos, c)));
    let name = sources()[BOXES].1;
    let fields = FIELDS.iter().flat_map(|w| crate::stages::programs_of_both(&written_source(w), name, &params, eps_ko, Z4C_FIELDS + w.fields()));
    stages.chain(fluids).chain(fields).collect()
}

fn kernels_in(texts: &[String]) -> usize {
    hash_all(texts.iter().cloned())
}

/// Of the programs that one run compiles, with its own options printed into them; `which` of the [`sources`], for `nf` fields per point,
/// with this `matter` in its boxes.
fn kernels_of(which: usize, matter: Option<&Field>, nf: usize, e: &Equations, stars: Option<&Problem>) -> Result<usize, String> {
    let (source, name) = source_of(which, matter)?;
    let stage = crate::stages::programs_of_both(&source, name, &e.params, e.eps_ko, nf);
    Ok(hash_all(stage.into_iter().chain(stars.map(|p| star::fluid_program(p.magnetised(), p.neutrinos(), p.coupling())))))
}

/// The first computer's opening, before the run's initial data: the same program at the other end? The other's cards, and what is free
/// there.
pub(super) fn greet(link: &Link) -> Result<(Vec<(usize, String)>, Free), String> {
    greet_as(link, env!("CARGO_PKG_VERSION"), all_kernels())
}

fn greet_as(link: &Link, version: &str, kernels: usize) -> Result<(Vec<(usize, String)>, Free), String> {
    let mut w = Writer::default();
    w.text(version).int(kernels);
    link.say(Kind::Command, w.0)?;
    let answer = link.hear(Kind::Answer, false)?;
    let r = &mut Reader(&answer);
    let cards = r.list(|r| Ok((r.int()?, r.text()?)))?;
    let free = Free { cards: (0..cards.len()).map(|_| r.real()).collect::<Result<_, _>>()?, processor: (r.int()? != 0).then(|| r.real()).transpose()? };
    Ok((cards, free))
}

/// The second computer's side of [`greet`].
fn answer_greeting(link: &Link, cards: &[Gpu]) -> Result<(), String> {
    let greeting = link.hear(Kind::Command, false)?;
    let r = &mut Reader(&greeting);
    let (version, own) = (r.text()?, env!("CARGO_PKG_VERSION"));
    if version != own {
        return Err(format!("the computer with the run has Roemer {version}, the other one {own}: install the same on both"));
    }
    if r.int()? != all_kernels() {
        return Err("the two programs have the same version but different kernels: install the same Roemer on both".into());
    }
    let mut w = Writer::default();
    w.list(cards, |w, c| {
        let (number, name) = crate::device::card_name(&c.ctx);
        w.int(number).text(&name);
    });
    for c in cards {
        w.real(super::measure::free_memory(c)? as f64 / 1e9);
    }
    let processor = super::measure::free_processor_memory_gb();
    w.int(processor.is_some() as usize);
    if let Some(gb) = processor {
        w.real(gb);
    }
    link.say(Kind::Answer, w.0)
}

/// What the run needs, once its initial data are there; the answer: the other's cards, ready.
pub(super) fn invite(link: &Link, names: &[(usize, String)], nf: usize, run: &Evolves) -> Result<Vec<Theirs>, String> {
    invite_as(link, names, nf, run, kernels_of)
}

/// `kernels`: as [`kernels_of`].
fn invite_as(link: &Link, names: &[(usize, String)], nf: usize, run: &Evolves, kernels: impl Fn(usize, Option<&Field>, usize, &Equations, Option<&Problem>) -> Result<usize, String>) -> Result<Vec<Theirs>, String> {
    let (which, equations, more, matter, stars) = match run {
        Evolves::Boxes { matter, newrad, equations } => (BOXES, *equations, [*newrad, false], *matter, None),
        Evolves::Periodic(t) => (PERIODIC, t.equations, [t.lapse, t.at_rest], None, None),
        Evolves::Stars { problem, .. } => (STARS, problem.equations(), [false; 2], None, Some(*problem)),
    };
    let mut w = Writer::default();
    w.int(which).int(nf).int(more[0] as usize).int(more[1] as usize);
    write_equations(&mut w, &equations);
    Field::write(matter, &mut w);
    w.list(names, |w, n| _ = w.int(n.0).text(&n.1)).int(kernels(which, matter, nf, &equations, stars)?);
    if let Some(problem) = stars {
        problem.write(&mut w);
    }
    if let Evolves::Stars { table, .. } = run {
        w.int(table.map_or(0, <[f64]>::len));
    }
    link.say(Kind::Command, w.0)?;
    if let Evolves::Stars { table: Some(table), .. } = run {
        link.give_values(TABLE, table)?;
    }
    // (the other compiles its kernels first; those of a star or a field may take minutes)
    let answer = link.hear(Kind::Answer, stars.is_some() || matter.is_some())?;
    // (numbered in the run after this computer's)
    Reader(&answer).list(|r| Ok(Theirs { number: r.int()?, name: r.text()? }))
}

/// An equation of state's table on its way to the other computer.
const TABLE: Tag = Tag { what: What::Table, level: 0, stage: 0 };

/// The other computer of a run (`[device] computers`), from before the initial data until its evolution.
pub struct Partner {
    link: Option<Link>,
    cards: Vec<Gpu>,
    block_points: Option<usize>,
    given: Option<Layer>,
    /// The other computer's cards, and what was free there when it answered.
    theirs: (Vec<(usize, String)>, Free),
}

/// How long the first tries to reach the second.
const CALL: Duration = Duration::from_secs(10);

/// The one address of `at` (`ADDRESS:PORT`).
fn address_of(at: &str) -> Result<SocketAddr, String> {
    let mut all: Vec<SocketAddr> = at.to_socket_addrs().map_err(|e| format!("{at}: {e}"))?.collect();
    all.dedup();
    match all[..] {
        [one] if !one.ip().is_unspecified() => Ok(one),
        [_] => Err(format!("{at} stands for every address of a computer: give the one of the cable between the two")),
        _ => Err(format!("{at} names {} addresses: give one", all.len())),
    }
}

impl Partner {
    /// Call the computer that `cards` names, where `roemer assist` listens.
    pub fn call(cards: &Cards, patience: Patience, log: &mut dyn FnMut(&str)) -> Result<Self, String> {
        let [at] = &cards.computers[..] else { return Err("[device] computers: one other computer".into()) };
        let (own, given) = (super::run::open(cards)?, super::run::given(cards)?);
        let (address, start) = (address_of(at)?, Instant::now());
        let socket = loop {
            match TcpStream::connect_timeout(&address, CALL.saturating_sub(start.elapsed()).max(Duration::from_millis(100))) {
                Ok(s) => break s,
                Err(e) if start.elapsed() < CALL && e.kind() == ErrorKind::ConnectionRefused => std::thread::sleep(Duration::from_millis(250)),
                Err(e) => return Err(format!("[device] computers: nothing answers at {at} ({e}); start `roemer assist --listen {at} --from ADDRESS` there first, ADDRESS being this computer's")),
            }
        };
        let link = Link::new(socket, own[0].ctx.clone(), patience)?;
        let theirs = greet(&link)?;
        log(&format!("the computer at {address} takes part with {}", in_words(&theirs.0)));
        Ok(Self { link: Some(link), cards: own, block_points: cards.block_points, given, theirs })
    }

    /// Before the initial data: does `rf` fit both computers ([`super::room::before`])? If not, the other learns why.
    pub(super) fn room_for(&mut self, rf: &RunFile, registry: &Registry, log: &mut dyn FnMut(&str)) -> roemer_core::Result<()> {
        let done = super::room::before(rf, registry, Some((&self.theirs.0, &self.theirs.1)), log);
        if let Err(e) = &done && let Some(link) = self.link.take() {
            link.say_failed(&e.to_string());
        }
        done
    }

    /// The evolution of `r` on the cards of both, which are timed with these parameters.
    pub fn tree(mut self, r: &RefinedTree, p: &Z4cParams, eps_ko: f64) -> Result<BlockedTree, String> {
        let options = Options { block_points: self.block_points, equations: Some(Equations::new(p, eps_ko)), ..Options::default() };
        BlockedTree::on(r, std::mem::take(&mut self.cards), options, self.given.take(), self.link.take())
    }

    /// The stars `ft` on the cards of both.
    pub fn stars(mut self, ft: &FluidTree) -> Result<BlockedFluidTree, String> {
        let options = Options { block_points: self.block_points, ..Options::default() };
        BlockedFluidTree::on_cards(ft, std::mem::take(&mut self.cards), options, self.given.take(), self.link.take())
    }

    /// The universe `ev` on the cards of both.
    pub fn universe(mut self, ev: &CosmoEvolver) -> Result<BlockedPeriodic, String> {
        let options = Options { block_points: self.block_points, ..Options::default() };
        BlockedPeriodic::on_cards(ev, std::mem::take(&mut self.cards), options, self.given.take(), self.link.take())
    }
}

impl std::fmt::Debug for Partner {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "Partner({})", self.link.as_ref().map_or("", |l| &l.peer))
    }
}

impl Drop for Partner {
    fn drop(&mut self) {
        if let Some(link) = &self.link {
            link.say_failed("its run ended before the evolution began");
        }
    }
}

fn in_words(cards: &[(usize, String)]) -> String {
    let each: Vec<String> = cards.iter().map(|(number, name)| format!("{number}: {name}")).collect();
    format!("{} card{} ({})", cards.len(), if cards.len() == 1 { "" } else { "s" }, each.join(", "))
}

/// `roemer assist`: the second computer, waiting for a run.
pub struct Assistant {
    listener: TcpListener,
    from: IpAddr,
}

impl Assistant {
    /// Listen at `at` (`ADDRESS:PORT`, an address of this computer) for the computer with the address `from`.
    pub fn listen(at: &str, from: &str) -> Result<Self, String> {
        let from: IpAddr = from.parse().map_err(|_| format!("--from {from}: the address of the computer with the run, such as 192.168.1.1"))?;
        if from.is_unspecified() {
            return Err(format!("--from {from}: this would let every computer in; give the address of the one with the run"));
        }
        let listener = TcpListener::bind(address_of(at).map_err(|e| format!("--listen {e}"))?).map_err(|e| format!("--listen {at}: {e}"))?;
        Ok(Self { listener, from: from.to_canonical() })
    }

    pub fn address(&self) -> Result<SocketAddr, String> {
        self.listener.local_addr().map_err(|e| e.to_string())
    }

    /// Wait for the run and do this computer's part of it on `cards`; returns when it is over. Only one connection is taken,
    /// and only from the address given; nobody else can connect while the run goes on.
    pub fn one_run(self, cards: &Cards, patience: Patience, log: &mut dyn FnMut(&str)) -> Result<(), String> {
        super::run::numbers(cards)?;
        let socket = loop {
            let (socket, who) = self.listener.accept().map_err(|e| format!("waiting for a run: {e}"))?;
            if who.ip().to_canonical() == self.from {
                log(&format!("a run from {who}"));
                break socket;
            }
            log(&format!("turned away: {who} is not the address given with --from ({})", self.from));
            super::link::turn_away(socket, "it takes no connection from this address (`roemer assist --from`)");
        };
        drop(self.listener);
        assist(socket, super::run::open(cards)?, patience)
    }
}

/// The second computer's part of a run that the first, at the other end of `socket`, starts; returns when the run is over.
pub fn assist(socket: TcpStream, cards: Vec<Gpu>, patience: Patience) -> Result<(), String> {
    let ctx = cards.first().ok_or("no card given")?.ctx.clone();
    let link = Link::new(socket, ctx, patience)?;
    let mut blocks = match join(&link, cards) {
        Ok(b) => b,
        Err(e) => {
            link.say_failed(&e);
            return Err(e);
        }
    };
    blocks.mail_mut().link = Some(link);
    let done = obey(&mut *blocks);
    if let (Err(e), Some(link)) = (&done, &blocks.mail().link) {
        link.say_failed(e);
    }
    // (only the first gives orders)
    let _ = blocks.wait();
    blocks.mail_mut().link = None;
    done
}

/// From the greeting to blocks without boxes yet.
fn join(link: &Link, cards: Vec<Gpu>) -> Result<Box<dyn Shared>, String> {
    answer_greeting(link, &cards)?;
    // (the first may compute initial data for hours)
    let invitation = link.hear(Kind::Command, true)?;
    let r = &mut Reader(&invitation);
    let (which, nf, more, equations) = (r.int()?, r.int()?, [r.int()? != 0, r.int()? != 0], read_equations(r)?);
    let matter = Field::read(r, nf)?;
    let mut names = r.list(|r| Ok((r.int()?, r.text()?)))?;
    let kernels = r.int()?;
    let stars = if which == STARS { Some((Problem::read(r, equations)?, r.int()?)) } else { None };
    if kernels != kernels_of(which, matter.as_ref(), nf, &equations, stars.as_ref().map(|s| &s.0))? {
        let with = matter.map_or_else(String::new, |m| format!(" with the matter '{}'", m.name));
        return Err(format!("the two computers would compile different kernels for this run{with}: install the same Roemer on both"));
    }
    let source = source_of(which, matter.as_ref())?.0;
    // the cards say who they are, and are timed
    let meet = |cards: &Here<Card>, names: &mut Vec<(usize, String)>, work: &Work| {
        let own: Vec<_> = cards.iter().map(|c| (c.number, c.name.clone())).collect();
        let mut w = Writer::default();
        w.list(&own, |w, (number, name)| _ = w.int(*number).text(name));
        names.extend(own);
        link.say(Kind::Answer, w.0)?;
        super::measure::answer(link, cards, nf, work)
    };
    if which == PERIODIC {
        let timed = Timed { equations, lapse: more[0], at_rest: more[1] };
        let (cards, kernels) = periodic::ready(cards, &source, names.len())?;
        meet(&cards, &mut names, &Work::Universe(kernels.each(), timed))?;
        return Ok(Box::new(BlockedPeriodic::empty(cards, kernels, names, nf, timed, None)?));
    }
    if let Some((problem, len)) = stars {
        let table = if problem.tabulated() { Some(link.take_values(TABLE, len)?) } else { None };
        let ready = star::ready(cards, &problem, table.as_deref(), names.len())?;
        drop(table);
        meet(&ready.cards, &mut names, &Work::Tree(equations))?;
        return Ok(Box::new(BlockedFluidTree::empty(ready, names, problem, None)?));
    }
    let cards = BlockedTree::ready(cards, &source, names.len())?;
    meet(&cards, &mut names, &Work::Tree(equations))?;
    // (the first alone cuts and shares)
    Ok(Box::new(BlockedTree::empty(cards, names, nf, more[0], Options::default(), None, None)?))
}

/// Do what the first computer orders, until the end.
fn obey(blocks: &mut dyn Shared) -> Result<(), String> {
    loop {
        let order = blocks.mail().link.as_ref().expect("a link").hear(Kind::Command, true)?;
        match Order::decode(&order)? {
            Order::End => return Ok(()),
            order => blocks.obey(order)?,
        }
    }
}

#[cfg(test)]
pub(super) mod tests;
