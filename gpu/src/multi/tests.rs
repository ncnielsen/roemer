//! S2 of `plan_multi_gpu.md`: one uniform grid in blocks on several cards is identical, in every bit, to one card and to
//! the processor. (In emulation: `--features emulate`; on a machine with fewer cards the tests skip what they
//! cannot open.)

use super::cuts::{contiguous, Cuts};
use super::*;
use crate::z4c_tests::{em_grid, test_grid};
use crate::{gpu_available, GpuZ4c};

const N: usize = 33;
const H: f64 = 0.3;
const DT: f64 = 0.25 * H;
const EPS: f64 = 0.05;

fn differing(a: &[f64], b: &[f64]) -> usize {
    assert_eq!(a.len(), b.len());
    a.iter().zip(b).filter(|(x, y)| x.to_bits() != y.to_bits()).count()
}

/// The cards 0..k, if the machine has them.
fn open(k: usize) -> Option<Vec<Gpu>> {
    let cards = (0..k).map(Gpu::open).collect::<Result<Vec<_>, _>>();
    if let Err(e) = &cards {
        println!("skipped on {k} cards: {e}");
    }
    cards.ok()
}

/// Block b's card: in order, in reverse, and scattered (a fixed pseudo-random sequence), each different one once.
fn assignments(blocks: usize, cards: usize) -> Vec<(&'static str, Vec<usize>)> {
    let normal = contiguous(blocks, cards);
    let reversed = normal.iter().rev().copied().collect();
    let mut x = 12345u32;
    let scattered = (0..blocks).map(|_| { x = x.wrapping_mul(1103515245).wrapping_add(12345); (x >> 16) as usize % cards }).collect();
    let mut all = vec![("in order", normal), ("reversed", reversed), ("scattered", scattered)];
    let mut seen = Vec::new();
    all.retain(|(_, a)| !seen.contains(a) && { seen.push(a.clone()); true });
    all
}

fn grids() -> [(&'static str, Z4cGrid); 3] {
    let mut newrad = test_grid(N, H);
    newrad.set_radpower(Some(4.0));
    [("vacuum, Sommerfeld", test_grid(N, H)), ("vacuum, NewRad", newrad), ("Einstein–Maxwell, NewRad", em_grid(N, H))]
}

/// `steps` steps of `g` in blocks.
fn blocked(g: &Z4cGrid, cuts: &Cuts, cards: Vec<Gpu>, card_of: &[usize], steps: usize, left_out: LeftOut) -> Vec<f64> {
    let mut b = BlockedZ4c::new(g, cuts, cards, card_of).unwrap();
    b.left_out = left_out;
    let p = Z4cParams::default();
    for _ in 0..steps {
        b.step_rk4(DT, &p, EPS).unwrap();
    }
    let mut out = vec![0.0; g.raw().len()];
    b.download_state(&mut out).unwrap();
    out
}

/// `g` in blocks of about each of `targets` points on each number of `cards`, every assignment, `steps` steps: 0 values
/// differ from `GpuZ4c` on one card and from the processor.
fn matches_one_card(name: &str, g: &Z4cGrid, targets: &[usize], cards: &[usize], steps: usize) {
    let p = Z4cParams::default();
    let mut one = GpuZ4c::for_grid(g, crate::Storage::Rk4).unwrap();
    one.set_radpower(g.radpower()).unwrap();
    let mut cpu = g.clone();
    for _ in 0..steps {
        one.step_rk4(DT, &p, EPS).unwrap();
        cpu.step_rk4(DT, &p, EPS);
    }
    let mut reference = vec![0.0; g.raw().len()];
    one.download_state(&mut reference).unwrap();
    assert!(reference.iter().all(|v| v.is_finite()), "{name}: the reference blew up");
    assert_eq!(differing(&reference, cpu.raw()), 0, "{name}: one card and the processor");
    assert!(differing(&reference, g.raw()) > reference.len() / 2, "{name}: the state must change");
    for &target in targets {
        let cuts = Cuts::new(N, target);
        let blocks = cuts.blocks().len();
        for &k in cards {
            for (order, card_of) in assignments(blocks, k) {
                let Some(cards) = open(k) else { continue };
                let out = blocked(g, &cuts, cards, &card_of, steps, LeftOut::Nothing);
                let d = differing(&out, &reference);
                println!("GM1 {name}, {steps} steps: {blocks} blocks (about {target}), {k} cards, {order}: {d} of {} values differ", out.len());
                assert_eq!(d, 0);
            }
        }
    }
}

/// GM1: blocks on several cards are computationally equivalent to one card, for each kind of grid.
#[test]
fn blocks_on_several_cards_match_one_card() {
    if !gpu_available() {
        println!("GM1 skipped: no GPU device");
        return;
    }
    let [sommerfeld, newrad, maxwell] = grids();
    matches_one_card(sommerfeld.0, &sommerfeld.1, &[16], &[2], 2);
    matches_one_card(newrad.0, &newrad.1, &[11], &[3], 2);
    matches_one_card(maxwell.0, &maxwell.1, &[16], &[2], 2);
}

/// GM1, the whole matrix of the plan's pass mark: 20 steps, blocks of about 8, 11, 16 and 33 points, 1, 2 and 3 cards.
#[test]
#[ignore = "about 20 minutes of one processor thread in emulation; run it before a merge"]
fn blocks_on_several_cards_match_one_card_whole_matrix() {
    for (name, g) in grids() {
        matches_one_card(name, &g, &[8, 11, 16, 33], &[1, 2, 3], 20);
    }
}

/// GM2: the test can fail. A message left out of the exchange, a copy that does not wait for the kernels that fill the mail, and
/// a filling that does not wait for the last copy each change the result. (The two events only in emulation, whose
/// cards run as late as the events allow; on a real card a race may go unnoticed.)
#[test]
fn what_is_left_out_of_an_exchange_is_noticed() {
    if !gpu_available() {
        println!("GM2 skipped: no GPU device");
        return;
    }
    let g = test_grid(N, H);
    let cuts = Cuts::new(N, 16);
    let card_of = contiguous(8, 2);
    let run = |left_out| Some(blocked(&g, &cuts, open(2)?, &card_of, 2, left_out));
    let Some(good) = run(LeftOut::Nothing) else { return };
    let emulated = cfg!(all(feature = "emulate", not(feature = "hip")));
    let left: &[LeftOut] = if emulated { &[LeftOut::Message, LeftOut::PackEvent, LeftOut::CopyEvent] } else { &[LeftOut::Message] };
    for &l in left {
        let bad = run(l).unwrap();
        let (d, nan) = (differing(&good, &bad), bad.iter().filter(|v| v.is_nan()).count());
        println!("GM2 without {l:?}: {d} of {} values differ, {nan} are NaN", bad.len());
        assert!(d > 0, "{l:?} was not noticed");
    }
}
