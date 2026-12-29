//! Stars of fluid on two processes (`plan_stars_many_gpus.md`, section 19).

use super::super::super::star::tests as cases;
use super::*;

fn no_cards() -> bool {
    let none = !crate::gpu_available() || super::cases::open(2).is_none();
    if none {
        println!("skipped: no two cards");
    }
    none
}

/// T2-a, a part.
#[test]
fn stars_on_two_computers_match_one_card() {
    if !no_cards() {
        on_two(1, None, || cases::on_two_computers(2));
        on_two(1, None, || cases::on_two_computers(3));
        on_two(2, Some(5), || cases::on_two_computers(3));
    }
}

/// T2-a, a longer part.
#[test]
#[ignore = "about 10 minutes in emulation; run it before a merge"]
fn stars_with_neutrinos_whose_boxes_merge_match_one_card_on_two_computers() {
    for (cards, seed) in [(1, None), (2, Some(5))] {
        on_two(cards, seed, cases::neutrinos_and_boxes_that_merge);
    }
}

/// T2-a, whole.
#[test]
#[ignore = "hours of a few processor threads in emulation; run it before a merge"]
fn stars_on_two_computers_match_one_card_whole_matrix() {
    for (cards, seed) in [(1, None), (2, Some(14))] {
        on_two(cards, seed, cases::whole_matrix);
    }
}

/// T2-b (2) and (3), T2-c.
#[test]
fn mistakes_with_stars_on_two_computers_are_noticed() {
    if !no_cards() {
        on_two(1, None, cases::mistakes_on_two_computers);
    }
}

/// T2-i.
#[test]
fn a_stars_failure_on_two_computers_is_as_on_one_card() {
    if !no_cards() {
        on_two(1, None, cases::failures);
        on_two(2, None, cases::failures);
    }
}

/// T2-l.
#[test]
fn unequal_computers_share_a_star_by_speed() {
    if !no_cards() {
        on_two(1, None, cases::on_unequal_cards);
    }
}

/// The orders of a star arrive as they were sent.
#[test]
fn a_stars_orders_arrive_as_they_were_sent() {
    let again = |o: Order| Order::decode(&o.encode()).unwrap();
    let numbers = [0.1 + 0.2, 1e-300, -0.0, f64::MIN_POSITIVE, 5.0, f64::INFINITY];
    assert!(matches!(again(Order::StepOfStars { dt: 0.1 }), Order::StepOfStars { dt: 0.1 }));
    assert!(matches!(again(Order::Excision(numbers)), Order::Excision(v) if v.map(f64::to_bits) == numbers.map(f64::to_bits)));
    assert!(matches!(again(Order::Ring(7)), Order::Ring(7)));
    for what in Given::ALL {
        assert!(matches!(again(Order::GiveStars(what)), Order::GiveStars(w) if w == what));
    }
}

/// T2-j: a run whose own programs differ on the two computers is refused by both, of stars and of boxes.
#[test]
fn different_programs_of_a_run_are_refused() {
    if no_cards() {
        return;
    }
    let (ft, z4c) = (cases::one_star_problem(), default_z4c_source());
    let runs = [Evolves::Stars { problem: &ft, table: None }, Evolves::Boxes { z4c: &z4c, newrad: false, equations: Equations::default() }];
    for run in &runs {
        let here = assistant("127.0.0.1");
        let to = here.address().unwrap();
        let second = std::thread::spawn(move || here.one_run(&Cards::default(), Patience::default(), &mut |_| ()));
        let link = greeted(TcpStream::connect(to).unwrap(), &super::cases::open(1).unwrap()[0]).unwrap();
        let e = invite_as(&link, &[], Z4C_FIELDS, run, |w, nf, e, s| kernels_of(w, nf, e, s).map(|h| h ^ 1)).map(|_| ()).unwrap_err();
        assert!(e.contains("would compile different kernels"), "{e}");
        assert!(second.join().unwrap().unwrap_err().contains("would compile different kernels"));
    }
}

/// Another option in the run's equations gives other programs, and both makers' texts are in the hash of every build.
#[test]
fn the_programs_of_a_run_follow_its_options() {
    let (e, problem) = (Equations::default(), cases::one_star_problem());
    let other = Equations::new(&e.params.with_formulation(Formulation::Ccz4), e.eps_ko);
    for (which, nf, stars) in [(0, Z4C_FIELDS, None), (PERIODIC, COSMO_FIELDS, None), (STARS, Z4C_FIELDS, Some(&problem))] {
        assert_ne!(kernels_of(which, nf, &e, stars).unwrap(), kernels_of(which, nf, &other, stars).unwrap());
    }
    for (source, name, fields) in sources() {
        let [nvidia, amd] = crate::stages::programs_of_both(&source, name, &e.params, e.eps_ko, fields[1]);
        println!("{name}: the two makers' programs are {}", if nvidia == amd { "the same" } else { "different" });
        assert!([nvidia, amd].contains(&crate::stages::program(&source, name, &e.params, e.eps_ko, fields[1])));
    }
}

#[cfg(all(feature = "emulate", not(feature = "hip")))]
mod emulated {
    use super::*;
    use crate::device::{card_bytes, reset_device_peak};
    use roemer_core::hydro::fluid_budget::PATHS;

    fn settled(b: &BlockedFluidTree) -> (usize, usize) {
        b.synchronize().unwrap();
        let link = || b.mail().link.as_ref().unwrap().traffic();
        let mut seen = link();
        loop {
            std::thread::sleep(Duration::from_millis(500));
            let now = link();
            if now == seen {
                return now;
            }
            seen = now;
        }
    }

    const HEADER: usize = 32;
    /// Bytes of a message of so many values.
    fn message(values: usize) -> usize {
        8 * values + HEADER * values.div_ceil(super::super::super::super::link::SLICE)
    }

    /// T2-f, one level cut once: the formula of the plan. At each of three stages 3 n² points of 22 values each way, and of 5 values two
    /// layers of cells to the lower block and three to the upper one; then the reports.
    #[test]
    fn a_step_of_a_star_sends_the_bytes_of_the_model() {
        if no_cards() {
            return;
        }
        on_two(1, None, || {
            for n in [33usize, 97] {
                let mut b = cases::in_blocks(&cases::one_star(n), 2);
                let before = settled(&b);
                b.step(0.05).unwrap();
                let after = settled(&b);
                let (nc, lower) = (n - 1, 2 * (n / 4));
                let points = message(3 * n * n * Z4C_FIELDS);
                let active = nc - 2 * 2;
                // the faces on the upper block: those with x above the cut, and one side of the two across x
                let faces = active * active + 4 * active * (nc - 2 - lower);
                let flags = 7 * 4;
                let first = 3 * (points + message(5 * 3 * nc * nc)) + message(flags) + HEADER + HEADER + Order::StepOfStars { dt: 0.05 }.encode().len();
                let second = 3 * (points + message(5 * 2 * nc * nc)) + message(flags + 2 * PATHS * (nc - lower) * nc + 3 * faces) + HEADER;
                let found = (after.0 - before.0, after.1 - before.1);
                println!("T2-f {n}³: a step sends {} and receives {} bytes; by the model {first} and {second}", found.0, found.1);
                assert_eq!(found, (first, second));
            }
        });
    }

    /// T2-f, a refined magnetised star with M1: what crosses is what the plan's lists say, and the reports.
    #[test]
    fn a_step_of_a_refined_star_sends_what_its_lists_say() {
        if no_cards() {
            return;
        }
        on_two(1, None, || {
            let (_, ft) = cases::of_every_physics().pop().unwrap();
            let mut b = cases::in_blocks(&ft, 2);
            let listed = |b: &BlockedFluidTree| (b.mail().crossed.iter().sum::<usize>(), b.mail().slices);
            let (before, lists) = (settled(&b), listed(&b));
            b.step(0.05).unwrap();
            let (after, listed) = (settled(&b), listed(&b));
            let exchanged = 8 * (listed.0 - lists.0) + HEADER * (listed.1 - lists.1);
            let all = after.0 - before.0 + after.1 - before.1;
            let reports = b.report_bytes();
            println!("T2-f refined: {all} bytes both ways, {exchanged} of them exchanges, {reports} reports and the order");
            assert_eq!(all, exchanged + reports);
        });
    }

    /// T2-g and T2-h: every byte on the card of either computer, for each kind of physics; the second's own memory.
    #[test]
    fn a_star_on_two_computers_takes_the_memory_that_check_says() {
        if no_cards() {
            return;
        }
        let mut all = cases::of_every_physics();
        all.push(("one level of 65³", cases::one_star(65)));
        takes_the_memory_that_check_says(all);
    }

    /// The same where the messages fill every buffer of the cable.
    #[test]
    #[ignore = "takes 10 GB of the processor's memory"]
    fn a_large_star_on_two_computers_takes_the_memory_that_check_says() {
        if !no_cards() {
            [97, 129, 145].into_iter().for_each(|n| takes_the_memory_that_check_says(vec![("one level", cases::one_star(n))]));
        }
    }

    fn takes_the_memory_that_check_says(all: Vec<(&str, FluidTree)>) {
        let mut off = Vec::new();
        for (name, mut ft) in all {
            on_two(1, None, || {
                reset_device_peak();
                let mut b = cases::in_blocks(&ft, 2);
                let estimate = b.estimate(&ft);
                b.step(0.02).unwrap();
                b.download_into(&mut ft).unwrap();
                let (here, peak) = card_bytes(0);
                drop(b);
                let (card, process) = SECOND.with_borrow(|s| s.as_ref().unwrap().peaks());
                println!("T2-g {name}: {here} (at most {peak}) and (at most) {card} bytes on the cards, {:?} estimated; T2-h: the second's own memory {:.1} MB, {:.1} MB estimated", estimate.cards, (process - card) as f64 / 1e6, estimate.processors[1] as f64 / 1e6);
                // (the second says its most only: while the mail grows, the one value that it had before is there too)
                if [here, peak - 8, card - 8] != [estimate.cards[0], estimate.cards[0], estimate.cards[1]] || process - card > estimate.processors[1] + 50_000_000 {
                    off.push(name);
                }
            });
        }
        assert!(off.is_empty(), "{off:?}");
    }
}
