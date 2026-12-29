//! A cosmological run on two processes (`plan_stars_many_gpus.md`, section 18).

use super::super::super::periodic::tests as cases;
use super::*;

/// U2-a, a part.
#[test]
fn a_universe_on_two_computers_matches_one_card() {
    if !crate::gpu_available() || super::cases::open(2).is_none() {
        println!("U2-a skipped: no two cards");
        return;
    }
    on_two(1, None, cases::on_two_computers);
    on_two(2, Some(5), cases::on_one_and_two);
}

/// U2-a, whole: the matrix of C1-a with one card on the second process, then with two, which run in a random order.
#[test]
#[ignore = "about an hour of a few processor threads in emulation; run it before a merge"]
fn a_universe_on_two_computers_matches_one_card_whole_matrix() {
    for (cards, seed) in [(1, None), (2, Some(14))] {
        on_two(cards, seed, cases::a_periodic_box_in_blocks_matches_one_card_whole_matrix);
    }
}

/// U2-b (2).
#[test]
fn a_universes_waits_are_noticed_when_left_out() {
    if cfg!(all(feature = "emulate", not(feature = "hip"))) {
        on_two(1, None, cases::without_the_waits);
    }
}

/// The numbers of a step arrive as they were sent, and what is for another kind of run is refused.
#[test]
fn a_step_of_a_universe_arrives_as_it_was_sent() {
    let stages = std::array::from_fn(|k| Background { lapse: [0.1 + k as f64, 1.0 / 3.0, -f64::MIN_POSITIVE], floor: 1e-300 * k as f64 });
    let sent = Order::StepOfUniverse { dt: 0.1 + 0.2, equations: Equations::default(), stages }.encode();
    let Order::StepOfUniverse { dt, equations, stages: arrived } = Order::decode(&sent).unwrap() else { panic!("another order") };
    assert_eq!((dt.to_bits(), equations, arrived), ((0.1f64 + 0.2).to_bits(), Equations::default(), stages));
    assert!(Order::decode(&sent[..sent.len() - 8]).is_err());
}

#[cfg(all(feature = "emulate", not(feature = "hip")))]
mod emulated {
    use super::*;
    use crate::device::{card_bytes, reset_device_peak, set_card_limit};

    fn link_to(second: &Second) -> Link {
        let link = Link::new(second.call(), super::super::cases::open(1).unwrap()[0].ctx.clone(), Patience::default()).unwrap();
        greet(&link).unwrap();
        link
    }

    /// The number of values each way at every stage of a box of `n` points per side cut once.
    fn halo(n: usize) -> usize {
        2 * 3 * (n + 6) * (n + 6) * COSMO_FIELDS
    }

    /// U2-e.
    #[test]
    fn a_step_of_a_universe_sends_the_bytes_of_the_model() {
        use super::super::super::super::link::SLICE;
        let second = Second::start(1, None);
        for n in [24usize, 64] {
            let mut b = cases::plain(n, Options::default(), link_to(&second)).unwrap().1;
            assert_eq!(b.plan().cards(), [0, 1], "cut once");
            let settled = |b: &BlockedPeriodic| {
                b.synchronize().unwrap();
                let mut seen = b.mail().link.as_ref().unwrap().traffic();
                loop {
                    std::thread::sleep(Duration::from_millis(500));
                    let now = b.mail().link.as_ref().unwrap().traffic();
                    if now == seen {
                        return now;
                    }
                    seen = now;
                }
            };
            let before = settled(&b);
            b.step(0.01, 0.1).unwrap();
            let after = settled(&b);
            let stage = 8 * halo(n) + 32 * halo(n).div_ceil(SLICE);
            let order = 32 + Order::StepOfUniverse { dt: 0.01, equations: Equations::default(), stages: Default::default() }.encode().len();
            println!("{n}³: a step sends {} and receives {} bytes; a stage by the model {stage} in {} slices, an order {order}", after.0 - before.0, after.1 - before.1, halo(n).div_ceil(SLICE));
            assert_eq!((after.0 - before.0, after.1 - before.1), (4 * stage + order, 4 * stage));
        }
    }

    /// U2-f: both cards hold what `roemer check` says; with too little on both the error names the card, and the second learns why.
    #[test]
    fn a_universes_memory_on_two_computers_is_as_estimated() {
        let second = Second::start(1, None);
        reset_device_peak();
        let (ev, mut b) = cases::plain(48, Options { block_points: Some(16), ..Options::default() }, link_to(&second)).unwrap();
        b.step(0.01, ev.tau).unwrap();
        let (estimate, own) = (b.plan().bytes(COSMO_FIELDS, 2), b.held()[0]);
        drop(b);
        // (the peak: nothing beside the blocks is on the cards once they are built, and the timing's blocks are smaller)
        let held = [card_bytes(0).1, second.peaks().0];
        println!("estimated {estimate:?}, held at most {held:?}, by the first's own count {own}");
        assert_eq!((&held[..], own), (&estimate[..], estimate[0]));
        let little = estimate[0] / 2;
        let second = Second::limited(1, None, Some(little));
        set_card_limit(Some(little));
        let e = cases::plain(48, Options { block_points: Some(16), ..Options::default() }, link_to(&second)).map(|_| ()).unwrap_err();
        set_card_limit(None);
        println!("{e}");
        assert!(e.starts_with("not enough GPU memory on ") && e.contains(": card "), "{e}");
    }

    /// U2-g: the second computer's own memory, beside what is on its card.
    #[test]
    #[ignore = "about 10 GB of memory; run it alone"]
    fn the_second_computer_keeps_no_universe() {
        let own = |n: usize| {
            let second = Second::start(1, None);
            let (ev, mut b) = cases::plain(n, Options { block_points: Some(n / 2), ..Options::default() }, link_to(&second)).unwrap();
            b.step(0.001, ev.tau).unwrap();
            let mut back = vec![0.0; ev.grid.raw().len()];
            b.download(&mut back).unwrap();
            drop(b);
            let (card, process) = second.peaks();
            println!("{n}³: the second process held {:.3} GB at most, {:.3} GB of them its card's: {:.3} GB its own", process as f64 / 1e9, card as f64 / 1e9, (process - card) as f64 / 1e9);
            process - card
        };
        let (small, large) = (own(96), own(128));
        assert!(large < 500_000_000 && large as f64 <= 1.1 * small as f64);
    }
}
