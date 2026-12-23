//! N-a of `plan_multi_gpu.md` (4k): one run on two processes that talk over 127.0.0.1 is computationally equivalent (identical to
//! the last bit) to one card's, over every box and time history. The second process is this test program again.

use super::super::tests as cases;
use super::*;
use std::cell::RefCell;
use std::io::{BufRead, BufReader};
use std::net::TcpListener;
use std::process::{Child, Command, Stdio};

const CARDS: &str = "ROEMER_TEST_SECOND_CARDS";
const SEED: &str = "ROEMER_TEST_SECOND_SEED";

/// The second process, and how many cards it has.
struct Second {
    child: Child,
    address: String,
    cards: usize,
}

impl Second {
    /// `seed`: the order in which its emulated cards run (none: as late as allowed).
    fn start(cards: usize, seed: Option<u64>) -> Self {
        let mut command = Command::new(std::env::current_exe().unwrap());
        command.args(["--exact", "multi::pair::tests::the_second_process", "--ignored", "--nocapture"]).env(CARDS, cards.to_string()).stdout(Stdio::piped());
        if let Some(s) = seed {
            command.env(SEED, s.to_string());
        }
        let mut child = command.spawn().unwrap();
        let mut lines = BufReader::new(child.stdout.take().unwrap()).lines();
        let address = lines.find_map(|l| l.unwrap().split_once("listens on ").map(|x| x.1.to_string())).expect("the second process's address");
        // (what else it says goes nowhere, but must be read)
        std::thread::spawn(move || lines.for_each(drop));
        Self { child, address, cards }
    }

    fn call(&self) -> TcpStream {
        TcpStream::connect(&self.address).unwrap()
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

/// Run `f` with the last `cards` cards of every [`super::super::BlockedTree`] on a second process.
fn on_two(cards: usize, seed: Option<u64>, f: impl FnOnce()) {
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
    for socket in listener.incoming() {
        let cards = cases::open(cards.parse().unwrap()).unwrap();
        if let Err(e) = assist(socket.unwrap(), cards, Patience::default()) {
            eprintln!("the second process: {e}");
        }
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
