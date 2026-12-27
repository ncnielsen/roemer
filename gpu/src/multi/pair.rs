//! One run on two computers (`plan_multi_gpu.md`, 4k). The first has the run file, the tree and the disk; it cuts the boxes, and
//! before each call of the stepper sends the second an [`Order`]. Both then walk through the same levels and stages, each
//! issuing its own cards' work, so either knows which message must come next. The second ([`assist`]) keeps no fields, only the
//! plan, its cards' blocks and the link's buffers.

use super::cuts::Cuts;
use super::layout::{BoxAt, LevelPlan, Options};
use super::link::{Kind, Link, Patience};
use super::machine::Layer;
use super::room::Free;
use super::stage::Equations;
use super::tree::{BlockedTree, Shape, Stencil, Values};
use crate::{default_z4c_source, kernel_numbers, Gpu};
use numerical_relativity::mesh::join::JoinOrder;
use numerical_relativity::mesh::refinement_tree::BoxMove;
use numerical_relativity::mesh::refinement_tree::RefinedTree;
use numerical_relativity::run::cards::Cards;
use numerical_relativity::run::registry::Registry;
use numerical_relativity::run::runfile::RunFile;
use numerical_relativity::spacetime::z4c::{DissipationWeight, DriverCoefficient, Formulation, Lapse, RicciGamma, Shift, Z4cParams, Z4C_FIELDS};
use std::io::ErrorKind;
use std::net::{IpAddr, SocketAddr, TcpListener, TcpStream, ToSocketAddrs};
use std::ops::Range;
use std::time::{Duration, Instant};

/// What the second computer does next, beside the first.
#[derive(Clone, Debug)]
pub(super) enum Order {
    /// Replace everything by these boxes; the values follow.
    Build(Shape),
    Step { dt: f64, equations: Equations },
    Move { shifts: Vec<BoxMove>, origins: Vec<Vec<[f64; 3]>> },
    /// Send these fields of a box.
    Give { level: usize, bx: usize, old: bool, fields: Range<usize> },
    /// Send the shift at these stencils.
    Shift(Vec<Stencil>),
    End,
}

/// Numbers and words as bytes, little-endian.
#[derive(Default)]
struct Writer(Vec<u8>);

impl Writer {
    fn int(&mut self, v: usize) -> &mut Self {
        self.0.extend((v as u64).to_le_bytes());
        self
    }

    fn real(&mut self, v: f64) -> &mut Self {
        self.int(v.to_bits() as usize)
    }

    fn text(&mut self, v: &str) -> &mut Self {
        self.int(v.len()).0.extend(v.as_bytes());
        self
    }

    fn list<T>(&mut self, all: &[T], each: impl Fn(&mut Self, &T)) -> &mut Self {
        self.int(all.len());
        all.iter().for_each(|v| each(self, v));
        self
    }
}

struct Reader<'a>(&'a [u8]);

impl Reader<'_> {
    fn bytes(&mut self, n: usize) -> Result<&[u8], String> {
        let (now, rest) = self.0.split_at_checked(n).ok_or("an order that ends too early")?;
        self.0 = rest;
        Ok(now)
    }

    fn int(&mut self) -> Result<usize, String> {
        Ok(u64::from_le_bytes(self.bytes(8)?.try_into().expect("8 bytes")) as usize)
    }

    fn real(&mut self) -> Result<f64, String> {
        self.int().map(|v| f64::from_bits(v as u64))
    }

    fn text(&mut self) -> Result<String, String> {
        let n = self.int()?;
        Ok(String::from_utf8_lossy(self.bytes(n)?).into_owned())
    }

    fn list<T>(&mut self, each: impl Fn(&mut Self) -> Result<T, String>) -> Result<Vec<T>, String> {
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
        w.int(b.n).real(b.h).int(b.parent).int(b.join.points());
        b.origin.iter().for_each(|v| _ = w.real(*v));
    });
    w.list(p.cuts(), |w, c| c.starts().iter().for_each(|axis| _ = w.list(axis, |w, v| _ = w.int(*v))));
    w.list(&p.cards(), |w, c| _ = w.int(*c)).int(p.in_pieces as usize);
}

fn read_plan(r: &mut Reader) -> Result<LevelPlan, String> {
    let boxes = r.list(|r| Ok(BoxAt { n: r.int()?, h: r.real()?, parent: r.int()?, join: JoinOrder::of(r.int()?).ok_or("a box joined in an unknown order")?, origin: r.three(|r| r.real())? }))?;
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
    w.real(e.eps_ko);
}

fn read_equations(r: &mut Reader) -> Result<Equations, String> {
    fn of<T: Copy>(all: &[T], k: usize) -> Result<T, String> {
        all.get(k).copied().ok_or("equations with an unknown option".into())
    }
    let (formulation, lapse, shift) = (of(&FORMULATIONS, r.int()?)?, of(&LAPSES, r.int()?)?, r.int()?);
    let (by_lapse, weight, ricci, impose) = (r.int()? != 0, of(&WEIGHTS, r.int()?)?, of(&RICCI_GAMMAS, r.int()?)?, r.int()? != 0);
    let [ko_shift, kappa1, kappa2, eta] = [r.real()?, r.real()?, r.real()?, r.real()?];
    let params = Z4cParams::default()
        .with_formulation(formulation)
        .with_lapse(lapse)
        .with_shift(of(&shifts(eta), shift)?)
        .with_damping(kappa1, kappa2)
        .with_damping_divided_by_lapse(by_lapse)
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

pub(super) const ONE_COMPUTER: &str = "a run on two computers evolves vacuum or Maxwell fields; this run's matter needs one computer";

/// The kernels a run on two computers can use; both have the same ([`greet`]).
fn sources() -> [String; 1] {
    [default_z4c_source()]
}

/// FNV-1a: of the kernels' text, to see that both computers have the same.
fn hash(text: &str) -> usize {
    text.bytes().chain(super::BLOCK_SRC.bytes()).chain(crate::refine::REFINE_SRC.bytes()).fold(0xcbf2_9ce4_8422_2325u64, |h, b| (h ^ b as u64).wrapping_mul(0x100_0000_01b3)) as usize
}

/// Of every kernel this program could use, with the rates printed from the equations for the default options, in vacuum and with Maxwell fields.
fn all_kernels() -> usize {
    let Equations { params, eps_ko } = Equations::default();
    let programs = sources().into_iter().flat_map(|s| [0, 6].map(|matter| crate::stages::program(&s, "z4c_rk4_block", &params, eps_ko, Z4C_FIELDS + matter)));
    programs.fold(0, |h, p| h.rotate_left(1) ^ hash(&p))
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
pub(super) fn invite(link: &Link, names: &[(usize, String)], nf: usize, newrad: bool, z4c: &str, equations: &Equations) -> Result<Vec<Theirs>, String> {
    let Some(which) = sources().iter().position(|s| s == z4c) else {
        link.say_failed(ONE_COMPUTER);
        return Err(ONE_COMPUTER.into());
    };
    let mut w = Writer::default();
    w.int(which).int(nf).int(newrad as usize);
    write_equations(&mut w, equations);
    w.list(names, |w, n| _ = w.int(n.0).text(&n.1));
    link.say(Kind::Command, w.0)?;
    let answer = link.hear(Kind::Answer, false)?;
    // (numbered in the run after this computer's)
    Reader(&answer).list(|r| Ok(Theirs { number: r.int()?, name: r.text()? }))
}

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
    pub(super) fn room_for(&mut self, rf: &RunFile, registry: &Registry, log: &mut dyn FnMut(&str)) -> numerical_relativity::Result<()> {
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
    let mut tree = match join(link, cards) {
        Ok(t) => t,
        Err((link, e)) => {
            link.say_failed(&e);
            return Err(e);
        }
    };
    let done = obey(&mut tree);
    if let (Err(e), Some(link)) = (&done, &tree.mail.link) {
        link.say_failed(e);
    }
    // (only the first gives orders)
    let _ = tree.synchronize();
    tree.mail.link = None;
    done
}

fn join(link: Link, cards: Vec<Gpu>) -> Result<BlockedTree, (Link, String)> {
    let prepare = |link: &Link| {
        answer_greeting(link, &cards)?;
        // (the first may compute initial data for hours)
        let invitation = link.hear(Kind::Command, true)?;
        let r = &mut Reader(&invitation);
        let (which, nf, newrad, equations) = (r.int()?, r.int()?, r.int()? != 0, read_equations(r)?);
        let mut names = r.list(|r| Ok((r.int()?, r.text()?)))?;
        let z4c = sources().into_iter().nth(which).ok_or("an invitation to unknown kernels")?;
        let first = names.len();
        let cards = BlockedTree::ready(cards, &z4c, first)?;
        names.extend(cards.iter().map(|c| (c.number, c.name.clone())));
        Ok((cards, names, nf, newrad, equations))
    };
    let (cards, names, nf, newrad, equations) = match prepare(&link) {
        Ok(v) => v,
        Err(e) => return Err((link, e)),
    };
    let mut w = Writer::default();
    w.list(&names[cards.numbers().start..], |w, (number, name)| _ = w.int(*number).text(name));
    if let Err(e) = link.say(Kind::Answer, w.0).and_then(|_| super::measure::answer(&link, &cards, nf, &equations)) {
        return Err((link, e));
    }
    // (the first alone cuts and shares)
    let mut tree = match BlockedTree::empty(cards, names, nf, newrad, Options::default(), None, None) {
        Ok(t) => t,
        Err(e) => return Err((link, e)),
    };
    tree.mail.link = Some(link);
    Ok(tree)
}

/// Do what the first computer orders, until the end.
fn obey(tree: &mut BlockedTree) -> Result<(), String> {
    loop {
        let order = tree.mail.link.as_ref().expect("a link").hear(Kind::Command, true)?;
        match Order::decode(&order)? {
            Order::Build(shape) => tree.build(&shape, Values::Link)?,
            Order::Step { dt, equations } => tree.whole_step(dt, equations)?,
            Order::Move { shifts, origins } => tree.move_boxes(&shifts, &origins)?,
            Order::Give { level, bx, old, fields } => tree.give_box(level, bx, old, fields)?,
            Order::Shift(stencils) => tree.give_shift(&stencils)?,
            Order::End => return Ok(()),
        }
    }
}

#[cfg(test)]
pub(super) mod tests;
