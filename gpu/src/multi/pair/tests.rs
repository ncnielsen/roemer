//! N-a of `plan_multi_gpu.md` (4k): one run on two processes that talk over 127.0.0.1 is computationally equivalent (identical to
//! the last bit) to one card's, over every box and time history. The second process is this test program again.

use super::super::tests as cases;
use super::*;
use std::cell::RefCell;
use std::io::{BufRead, BufReader};
use std::net::TcpListener;
use std::process::{Child, Command, Stdio};

mod matter;
mod stars;
mod universe;

const CARDS: &str = "ROEMER_TEST_SECOND_CARDS";
const SEED: &str = "ROEMER_TEST_SECOND_SEED";
/// Bytes of each of the second's emulated cards.
const LIMIT: &str = "ROEMER_TEST_SECOND_LIMIT";

/// The second process, and how many cards it has.
struct Second {
    child: Child,
    address: String,
    cards: usize,
    /// What it says after each run.
    #[cfg_attr(any(feature = "hip", not(feature = "emulate")), allow(dead_code))]
    lines: std::sync::mpsc::Receiver<String>,
}

impl Second {
    /// `seed`: the order in which its emulated cards run (none: as late as allowed).
    fn start(cards: usize, seed: Option<u64>) -> Self {
        Self::limited(cards, seed, None)
    }

    fn limited(cards: usize, seed: Option<u64>, limit: Option<u64>) -> Self {
        let mut command = Command::new(std::env::current_exe().unwrap());
        command.args(["--exact", "multi::pair::tests::the_second_process", "--ignored", "--nocapture"]).env(CARDS, cards.to_string()).stdout(Stdio::piped());
        if let Some(s) = seed {
            command.env(SEED, s.to_string());
        }
        if let Some(l) = limit {
            command.env(LIMIT, l.to_string());
        }
        let mut child = command.spawn().unwrap();
        let mut lines = BufReader::new(child.stdout.take().unwrap()).lines();
        let address = lines.find_map(|l| l.unwrap().split_once("listens on ").map(|x| x.1.to_string())).expect("the second process's address");
        let (to, rest) = std::sync::mpsc::channel();
        std::thread::spawn(move || lines.map_while(Result::ok).for_each(|l| _ = to.send(l)));
        Self { child, address, cards, lines: rest }
    }

    fn call(&self) -> TcpStream {
        TcpStream::connect(&self.address).unwrap()
    }

    /// The most bytes that its first card and its process held, once a run is over.
    #[cfg(all(feature = "emulate", not(feature = "hip")))]
    fn peaks(&self) -> (u64, u64) {
        let line = std::iter::from_fn(|| self.lines.recv_timeout(Duration::from_secs(60)).ok()).find_map(|l| l.split_once("peaks: ").map(|x| x.1.to_string())).expect("its peaks");
        let (card, process) = line.split_once(' ').unwrap();
        (card.parse().unwrap(), process.parse().unwrap())
    }
}

impl Drop for Second {
    fn drop(&mut self) {
        let _ = self.child.kill();
        let _ = self.child.wait();
    }
}

thread_local! {
    static SECOND: RefCell<Option<Second>> = const { RefCell::new(None) };
}

/// Of k cards, how many are on this computer, and a connection to the other one (none if this one has them all: k no larger than
/// the second's number of cards).
pub(in crate::multi) fn share(k: usize) -> (usize, Option<TcpStream>) {
    SECOND.with_borrow(|s| match s {
        Some(s) if k > s.cards => (k - s.cards, Some(s.call())),
        _ => (k, None),
    })
}

/// The link over `socket` of a computer with this card, the greeting done.
pub(in crate::multi) fn greeted(socket: TcpStream, card: &Gpu) -> Result<Link, String> {
    let link = Link::new(socket, card.ctx.clone(), Patience::default())?;
    greet(&link).map(|_| link)
}

/// Run `f` with the last `cards` cards of every [`super::super::BlockedTree`] on a second process; not if there are fewer.
fn on_two(cards: usize, seed: Option<u64>, f: impl FnOnce()) {
    // (says so)
    if cases::open(cards).is_none() {
        return;
    }
    let second = Second::start(cards, seed);
    SECOND.set(Some(second));
    f();
    SECOND.set(None);
}

/// Not a test: what [`Second::start`] runs.
#[test]
#[ignore = "the second process of other tests"]
fn the_second_process() {
    let Ok(cards) = std::env::var(CARDS) else { return };
    let listener = TcpListener::bind("127.0.0.1:0").unwrap();
    println!("listens on {}", listener.local_addr().unwrap());
    cases::in_order(std::env::var(SEED).ok().map(|s| s.parse().unwrap()));
    #[cfg(all(feature = "emulate", not(feature = "hip")))]
    crate::device::set_card_limit(std::env::var(LIMIT).ok().map(|l| l.parse().unwrap()));
    for socket in listener.incoming() {
        let cards = cases::open(cards.parse().unwrap()).unwrap();
        if let Err(e) = assist(socket.unwrap(), cards, Patience::default()) {
            eprintln!("the second process: {e}");
        }
        #[cfg(all(feature = "emulate", not(feature = "hip")))]
        println!("peaks: {} {}", crate::device::card_bytes(0).1, resident_peak());
    }
}

/// N-a, short: a grid, a tree with fields and time histories, and boxes that move and merge, with 1 + 1, 2 + 1 and 1 + 2 cards.
#[test]
fn two_computers_match_one_card() {
    if !crate::gpu_available() || cases::open(2).is_none() {
        println!("N-a skipped: no two cards");
        return;
    }
    on_two(1, None, || {
        cases::one_grid_short(2);
        cases::a_tree_short(2);
        cases::a_move_and_a_merge(2);
        cases::a_tree_short(3);
    });
    on_two(2, Some(5), || cases::a_tree_short(3));
}

/// S7b-M: the second computer measures its card and the cable, the first plans with one set of numbers; 0 values differ, also when
/// another set makes other cuts (P-e), and too little memory over there is refused by name (P-f).
#[test]
fn two_computers_are_measured_and_planned() {
    if !crate::gpu_available() || cases::open(2).is_none() {
        println!("S7b-M skipped: no two cards");
        return;
    }
    on_two(1, None, super::super::planner::tests::on_two_computers);
}

/// N-a, whole: every case of GM1, GM3, GM6, GM7 and GM9 with one card on the second process, then with two; the second's cards run
/// as late as their events allow, or at random.
#[test]
#[ignore = "about an hour of a few processor threads in emulation; run it before a merge"]
fn two_computers_match_one_card_grids_and_trees() {
    for (cards, seed) in [(1, None), (2, Some(11))] {
        on_two(cards, seed, || {
            cases::blocks_on_several_cards_match_one_card_whole_matrix();
            cases::a_tree_in_blocks_matches_one_card_whole_matrix();
        });
    }
}

#[test]
#[ignore = "about an hour of a few processor threads in emulation; run it before a merge"]
fn two_computers_match_one_card_moves() {
    for (cards, seed) in [(1, Some(12)), (2, None)] {
        on_two(cards, seed, || {
            cases::moving_and_merging_boxes_match_one_card_whole_matrix();
            cases::regridding_matches_one_card_whole_matrix();
        });
    }
}

#[test]
#[ignore = "about an hour of a few processor threads in emulation; run it before a merge"]
fn two_computers_match_one_card_orders() {
    for (cards, seed) in [(1, None), (2, Some(13))] {
        on_two(cards, seed, cases::pieces_in_any_order_match_one_card_whole_matrix);
    }
}

/// N-b: the wait for what the cable brought left out changes values.
#[test]
fn an_upload_that_is_not_waited_for_is_noticed() {
    if !cfg!(all(feature = "emulate", not(feature = "hip"))) {
        return;
    }
    on_two(1, None, cases::without_the_upload);
}

fn assistant(from: &str) -> Assistant {
    Assistant::listen("127.0.0.1:0", from).unwrap()
}

/// N-e: addresses that mean every computer, and what is no address.
#[test]
fn only_one_address_is_listened_at_and_let_in() {
    for (at, from, says) in [
        ("0.0.0.0:0", "127.0.0.1", "every address"),
        ("[::]:0", "127.0.0.1", "every address"),
        ("127.0.0.1:0", "0.0.0.0", "every computer"),
        ("127.0.0.1:0", "::", "every computer"),
        ("127.0.0.1:0", "somewhere", "the address of the computer with the run"),
        ("127.0.0.1", "127.0.0.1", "--listen"),
    ] {
        let e = Assistant::listen(at, from).map(|_| ()).unwrap_err();
        assert!(e.contains(says), "{at}, {from}: {e}");
    }
    let cards = Cards { computers: vec!["127.0.0.1:0".into()], ..Cards::default() };
    assert!(address_of(&cards.computers[0]).is_ok() && address_of("0.0.0.0:1").is_err());
}

/// N-e: a caller from another address is told so, and the waiting goes on; another version or other kernels are refused with a
/// message on both sides; while one run is connected nobody else gets in.
#[test]
fn callers_that_do_not_belong_are_refused() {
    if !crate::gpu_available() {
        println!("N-e skipped: no card");
        return;
    }
    let ctx = || cases::open(1).unwrap()[0].ctx.clone();
    let link = |to: SocketAddr| Link::new(TcpStream::connect(to).unwrap(), ctx(), Patience::default()).unwrap();
    // (not waited for: it listens for a caller that never comes)
    let here = assistant("127.0.0.2");
    let to = here.address().unwrap();
    std::thread::spawn(move || here.one_run(&Cards::default(), Patience::default(), &mut |_| ()));
    for _ in 0..2 {
        let e = greet(&link(to)).unwrap_err();
        assert!(e.contains("takes no connection from this address"), "{e}");
    }
    let own = env!("CARGO_PKG_VERSION");
    // (another text of the periodic box's kernels alone)
    let others = |k: usize| {
        let mut texts = texts();
        texts[k] += "// (one line more)\n";
        kernels_in(&texts)
    };
    // (and another of a star's spacetime, and of its fluid with a field and neutrinos)
    let [periodic, spacetime, fluid] = [4, 8, 15].map(others);
    for (version, kernels, says) in [("0.1.0", all_kernels(), "has Roemer 0.1.0"), (own, all_kernels() ^ 1, "different kernels"), (own, periodic, "different kernels"), (own, spacetime, "different kernels"), (own, fluid, "different kernels")] {
        let here = assistant("127.0.0.1");
        let to = here.address().unwrap();
        let second = std::thread::spawn(move || here.one_run(&Cards::default(), Patience::default(), &mut |_| ()));
        let e = greet_as(&link(to), version, kernels).unwrap_err();
        assert!(e.contains(says) && e.contains("install the same"), "{e}");
        assert!(second.join().unwrap().unwrap_err().contains(says));
    }
    // a build with another wire format, before its greeting is looked at (which has the right version of the program): refused by name on
    // both sides, as caller and as the one called
    let wrong = super::super::link::WIRE - 1;
    let another = move |mut socket: TcpStream| {
        use std::io::{Read, Write};
        let mut own = [0; 32];
        socket.read_exact(&mut own).unwrap();
        assert_eq!(u16::from_le_bytes([own[4], own[5]]), super::super::link::WIRE, "it must learn this build's version");
        // (its header is otherwise whole; the checksum of the other version is not looked at)
        own[4..6].copy_from_slice(&wrong.to_le_bytes());
        socket.write_all(&own).unwrap();
        socket
    };
    let refused = |e: String| assert!(e.contains("the other computer (127.0.0.1:") && e.contains(&format!("version {wrong} of the wire format")) && e.contains("install the same Roemer on both"), "{e}");
    let here = assistant("127.0.0.1");
    let to = here.address().unwrap();
    let second = std::thread::spawn(move || here.one_run(&Cards::default(), Patience::default(), &mut |_| ()));
    let open = another(TcpStream::connect(to).unwrap());
    refused(second.join().unwrap().unwrap_err());
    drop(open);
    let listener = TcpListener::bind("127.0.0.1:0").unwrap();
    let to = listener.local_addr().unwrap();
    let old = std::thread::spawn(move || another(listener.accept().unwrap().0));
    refused(Partner::call(&Cards { computers: vec![to.to_string()], ..Cards::default() }, Patience::default(), &mut |_| ()).unwrap_err());
    drop(old.join().unwrap());
    let here = assistant("127.0.0.1");
    let to = here.address().unwrap();
    let second = std::thread::spawn(move || here.one_run(&Cards::default(), Patience::default(), &mut |_| ()));
    let mut log = Vec::new();
    let cards = Cards { computers: vec![to.to_string()], ..Cards::default() };
    let first = Partner::call(&cards, Patience::default(), &mut |l| log.push(l.to_string())).unwrap();
    assert!(log[0].contains("takes part with 1 card"), "{log:?}");
    assert_eq!(TcpStream::connect(to).unwrap_err().kind(), ErrorKind::ConnectionRefused);
    // a run that ends before its evolution says so
    drop(first);
    let e = second.join().unwrap().unwrap_err();
    assert!(e.contains("ended before the evolution began"), "{e}");
    // nobody there
    let e = Partner::call(&cards, Patience::default(), &mut |_| ()).map(|_| ()).unwrap_err();
    assert!(e.contains("nothing answers") && e.contains("roemer assist --listen"), "{e}");
}

/// The most memory this process has held, in bytes.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
fn resident_peak() -> u64 {
    let status = std::fs::read_to_string("/proc/self/status").unwrap();
    let line = status.lines().find(|l| l.starts_with("VmHWM:")).unwrap();
    line.split_whitespace().nth(1).unwrap().parse::<u64>().unwrap() * 1024
}

#[cfg(all(feature = "emulate", not(feature = "hip")))]
fn beside(second: &Second, t: &RefinedTree) -> Result<BlockedTree, String> {
    with_equal_cards(second, t, Options::default())
}

/// Every number given but the free memory of the cards, which is asked for: two equal cards and a quick cable, so that the shares do
/// not depend on what else this machine does.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
fn with_equal_cards(second: &Second, t: &RefinedTree, options: Options) -> Result<BlockedTree, String> {
    use roemer_core::run::machine::Between;
    let mut given = cases::saved(2);
    given.set.cards.iter_mut().for_each(|c| c.values[0] = None);
    given.set.links = vec![(Between::Computers, [Some(1.0), Some(100.0)])];
    let cards = cases::open(1).unwrap();
    let link = Link::new(second.call(), cards[0].ctx.clone(), Patience::default())?;
    greet(&link)?;
    BlockedTree::on(t, cards, options, Some(given), Some(link))
}

/// V-a of 4u: a second computer with 0.4 GB of processor memory free takes part in a run whose first needs more than that.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[test]
fn the_second_computer_keeps_no_tree() {
    let (second, t) = (Second::start(1, None), cases::r1(true));
    let mut given = cases::saved(2);
    given.set.cards.iter_mut().for_each(|c| c.values[0] = None);
    given.set.computers = vec![[None; 3], [Some(0.4), None, None]];
    let cards = cases::open(1).unwrap();
    let link = Link::new(second.call(), cards[0].ctx.clone(), Patience::default()).unwrap();
    greet(&link).unwrap();
    let b = BlockedTree::on(&t, cards, Options::default(), Some(given), Some(link)).unwrap();
    let need = b.processors_need();
    println!("the first needs {:.2} GB more, the second {:.2} GB", need[0] as f64 / 1e9, need[1] as f64 / 1e9);
    assert!(need[0] > 500_000_000 && need[1] < 400_000_000, "{need:?}");
}

/// N-f: what crosses the cable in a step of a box cut once, to the byte: at each of the four stages 3 × n² × 22 values each way and
/// their slices' headers; and one order.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[test]
fn a_step_sends_the_bytes_of_the_model() {
    use super::super::link::SLICE;
    use roemer_core::spacetime::{z4c::Z4cParams, z4c_grid::{Z4cBoundary, Z4cGrid}};
    let second = Second::start(1, None);
    for n in [33usize, 97] {
        let t = RefinedTree::new(vec![vec![(Z4cGrid::new(n, 0.1, Z4cBoundary::Sommerfeld), [0.0; 3])]]).unwrap();
        let mut b = beside(&second, &t).unwrap();
        if b.levels[0].plan.spots.len() != 2 {
            // (a box this small stays whole)
            drop(b);
            let options = Options { block_points: Some(n / 2 + 1), assign: |blocks, _| blocks.iter().map(|b| (b.lo[0] > 0) as usize).collect(), ..Options::default() };
            b = with_equal_cards(&second, &t, options).unwrap();
        }
        let (p, link) = (Z4cParams::default(), |b: &BlockedTree| b.mail.link.as_ref().unwrap().traffic());
        // (what is on the way when a call returns is waited for: nothing more for half a second)
        let settled = |b: &BlockedTree| {
            b.synchronize().unwrap();
            let mut seen = link(b);
            loop {
                std::thread::sleep(Duration::from_millis(500));
                let now = link(b);
                if now == seen {
                    return now;
                }
                seen = now;
            }
        };
        let before = settled(&b);
        b.step(0.02, &p, 0.1).unwrap();
        let after = settled(&b);
        let halo = 3 * n * n * 22;
        let stage = 8 * halo + 32 * halo.div_ceil(SLICE);
        let order = 32 + Order::Step { dt: 0.02, equations: Equations::new(&p, 0.1) }.encode().len();
        println!("{n}³ in {} blocks: a step sends {} and receives {} bytes; a stage by the model {stage}, an order {order}", b.levels[0].plan.spots.len(), after.0 - before.0, after.1 - before.1);
        assert_eq!((after.0 - before.0, after.1 - before.1), (4 * stage + order, 4 * stage));
    }
}

/// N-g: cards of different memory, here in the ratio of 24 to 16 GB: R1's merged boxes get shares that fit, as estimated on both;
/// with too little on both, the error names the card.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[test]
fn shares_fit_cards_of_different_memory() {
    use super::super::memory;
    use crate::device::{card_bytes, reset_device_peak, set_card_limit};
    let t = cases::r1(true);
    let estimate = |b: &BlockedTree| memory::bytes(&b.levels.iter().map(|l| l.plan.clone()).collect::<Vec<_>>(), 22, true, 2).unwrap();
    let equal = estimate(&beside(&Second::start(1, None), &t).unwrap());
    let all = equal.iter().sum::<u64>() as f64;
    let gb = |v: u64| v as f64 / 1e9;
    let (first, other) = ((0.69 * all) as u64, (0.46 * all) as u64);
    assert!(equal[1] > other, "nothing to do: {equal:?}");
    let second = Second::limited(1, None, Some(other));
    set_card_limit(Some(first));
    reset_device_peak();
    let b = beside(&second, &t).unwrap();
    let planned = estimate(&b);
    drop(b);
    let held = [card_bytes(0).1, second.peaks().0];
    println!("equal shares {:.3} + {:.3} GB; with {:.3} and {:.3} GB: {:.3} + {:.3} GB planned, {:.3} + {:.3} GB held", gb(equal[0]), gb(equal[1]), gb(first), gb(other), gb(planned[0]), gb(planned[1]), gb(held[0]), gb(held[1]));
    for (h, (p, most)) in held.iter().zip(planned.iter().zip([first, other])) {
        assert!((*h as f64 / *p as f64 - 1.0).abs() < 0.02 && *h <= most);
    }
    let second = Second::limited(1, None, Some((0.3 * all) as u64));
    set_card_limit(Some((0.3 * all) as u64));
    let e = beside(&second, &t).map(|_| ()).unwrap_err();
    set_card_limit(None);
    println!("{e}");
    assert!(e.starts_with("not enough GPU memory on ") && e.contains(": card ") && e.contains(" would hold ") && e.contains("free (measured)"), "{e}");
}

/// N-g, layout B of the plan (M/64 at the horizons and two more levels) on 24 and 16 GB: what fits and what does not, by the
/// estimate, which the test above holds against the cards.
#[test]
fn layout_b_on_24_and_16_gb() {
    use super::super::{machine::Machine, memory, model::Among, planner, run};
    use roemer_core::run::{registry::Registry, runfile::parse};
    let hole = |x: f64| format!("[[initial_data.puncture]]\nbare_mass = 0.5\nposition = [{x}, 0.0, 0.0]\n");
    let rf = parse(&format!("format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 1.0\npoints = 161\nlevels = 9\n[grid.chains]\nfirst_level = 5\npoints = 89\n[initial_data]\nkind = \"punctures\"\n{}{}[gauge]\ninitial = \"pre_collapsed\"\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n", hole(-3.257), hole(3.257))).unwrap();
    let mut layouts = Registry::builtin().box_layouts(&rf).unwrap();
    // the plan's own merged boxes: 193 points
    let mut planned = layouts[1].1.clone();
    planned[4..].iter_mut().for_each(|l| l[0].n = 193);
    layouts.push(("merged as in the plan", planned));
    for (when, boxes) in layouts {
        for speeds in [[1.0, 1.0], [1.0, 0.6]] {
            let room = [24e9, 16e9].map(|v| (0.97 * v) as u64);
            let (at, o) = (run::boxes_at(&boxes, Default::default()), Options::default());
            let mut m = Machine::of_speeds(&speeds);
            m.cards.iter_mut().zip([24.0, 16.0]).for_each(|(c, gb)| c.values[0].value = gb);
            let level = |l: usize, w: &[f64]| LevelPlan::among(at[l].clone(), l > 0, &o, &Among { weights: w.to_vec(), ..Among::all(&m) });
            let plans = |w: &[f64]| (0..at.len()).map(|l| level(l, w)).collect::<Vec<_>>();
            let gb = |p: &[LevelPlan]| memory::bytes(p, 22, true, 2).unwrap().iter().map(|&b| format!("{:.1}", b as f64 / 1e9)).collect::<Vec<_>>().join(" + ");
            let found = memory::fitting(at.len(), level, &speeds, &room, 22, true);
            println!("layout B {when}, speeds {speeds:?}: {} GB by speed, {} GB to fit", gb(&plans(&speeds)), found.as_deref().map_or("no shares found".into(), gb));
            let least = memory::bytes(&plans(&[1.0, 0.0]), 22, true, 2).unwrap()[0];
            // the planner finds shares wherever this does, and none slower
            let start = std::time::Instant::now();
            let chosen = planner::plan(&at, &o, &m, true);
            let seconds = start.elapsed().as_secs_f64();
            println!("    chosen in {seconds:.1} s: {}", chosen.as_ref().map_or_else(|e| e.clone(), |p| format!("{} GB, {:.1} s a step", gb(&p.levels), planner::step_time(&p.levels, &m))));
            // (the plan with a part for every card may take 10 % longer)
            assert!(found.is_none() || chosen.is_ok_and(|p| planner::step_time(&p.levels, &m) <= planner::step_time(found.as_ref().unwrap(), &m) * 1.1));
            match found {
                Some(p) => assert!(memory::bytes(&p, 22, true, 2).unwrap().iter().zip(room).all(|(b, r)| *b <= r)),
                // (only where the whole is nearly as large as both cards together)
                None => assert!(least as f64 > 0.9 * room.iter().sum::<u64>() as f64, "{least}"),
            }
        }
    }
}

/// N-i: the second computer's own memory, beside what is on its card: under 1 GB, and hardly more for a larger tree.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[test]
#[ignore = "about 10 GB of memory; run it alone"]
fn the_second_computer_keeps_no_fields() {
    use roemer_core::spacetime::z4c::Z4cParams;
    let own = |merged: bool| {
        let (second, t) = (Second::start(1, None), cases::r1(merged));
        let points: usize = t.levels.iter().flatten().map(|b| b.grid.n().pow(3)).sum();
        let mut b = beside(&second, &t).unwrap();
        b.step(0.1, &Z4cParams::default(), 0.1).unwrap();
        let mut back = cases::r1(merged);
        b.download_into(&mut back).unwrap();
        drop(b);
        let (card, process) = second.peaks();
        println!("{:.2} million points: the second process held {:.3} GB at most, {:.3} GB of them its card's: {:.3} GB its own", points as f64 / 1e6, process as f64 / 1e9, card as f64 / 1e9, (process - card) as f64 / 1e9);
        process - card
    };
    let (small, large) = (own(false), own(true));
    assert!(large < 1_000_000_000 && large as f64 <= 1.1 * small as f64);
}

/// Every set of options arrives at the other computer as it was sent, and an unknown one is refused.
#[test]
fn equations_arrive_as_they_were_sent() {
    use crate::printed_equations_tests::{all, options};
    for (p, eps) in all().map(options).flat_map(|(p, eps)| [(p, eps), (p.with_impose_algebraic_constraints(true), eps)]) {
        let (mut w, sent) = (Writer(Vec::new()), Equations::new(&p, eps));
        write_equations(&mut w, &sent);
        let mut r = Reader(&w.0);
        assert_eq!(read_equations(&mut r).unwrap(), sent);
        assert!(r.0.is_empty());
    }
    let mut w = Writer(Vec::new());
    write_equations(&mut w, &Equations::default());
    w.0[0] = 9;
    assert!(read_equations(&mut Reader(&w.0)).is_err());
}
