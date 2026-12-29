//! Run files with `[boundary] kind = "sommerfeld"`, and with another `fall_off`, on the GPU against the processor, in every bit of the output and of the
//! state at the end: every file of `solver/tests/common/outer_edge.rs` on one card, stopped on one device and resumed on the other, and where
//! the runner has it, on two cards in small blocks; a star with RAM expansion. (Two computers: `golden_computers.rs`.) On the processor
//! `outer_edge_runs.rs` shows that the key changes the runs.
//!
//! In emulation, halos and bands that have not been filled are NaN, so a block that took its edge from a point it does not hold would show it.
//!
//! `cargo test --release -p roemer-gpu --features emulate --test outer_edge_on_the_card`

#[path = "../../solver/tests/common/equality.rs"]
mod equality;
#[path = "../../solver/tests/common/outer_edge.rs"]
mod outer_edge;

use equality::{assert_same, on_gpu, scratch, Ended};
use outer_edge::{files, files_cubed, imposed::File, run};
use roemer_core::hydro::fluid_budget::FluidBudget;
use roemer_core::run::checkpoint::Payload;
use roemer_gpu::gpu_options;

fn no_device(test: &str) -> bool {
    let none = !roemer_gpu::gpu_available();
    if none {
        println!("{test} skipped: no GPU device");
    }
    none
}

/// Two equal cards with given numbers, so that each gets a part, and blocks of about 8 points.
fn two_cards(text: &str) -> String {
    let card = "[[device.machine.card]]\nfree_memory_gb = 24\nlaunch_us = 83\npoint_ns = 13.7\nhalo_point_ns = 2.2\nband_point_ns = 20.6\n";
    format!("{}gpus = 2\nblock_points = 8\n{card}{card}[[device.machine.link]]\nbetween = \"cards\"\ndelay_us = 40\ngb_per_s = 15\n", on_gpu(text))
}

/// The run without the two counts of ghost cells that fell back in the `mc` prolongation: a run on several cards does not count them and its log
/// says so (`RefinedFluidStepper::counts_fall_back`), so the budget of its checkpoint has other numbers there, and only there; and the section
/// `fluid.fall_back_uncounted` says from when they are missing.
fn without_fall_back(mut e: Ended) -> Ended {
    for s in e.sections.iter_mut().filter(|s| ["fluid.budget", "controller/budget"].contains(&s.name.as_str())) {
        let text = String::from_utf8(s.as_bytes().expect("text").to_vec()).unwrap();
        let (budget, rest) = text.split_once(" | ").map_or((&text[..], None), |(b, r)| (b, Some(r)));
        let mut b = FluidBudget::parse(budget).unwrap();
        (b.fell_back, b.parents_value) = (0, 0);
        s.payload = Payload::Bytes(rest.map_or(b.to_text(), |r| format!("{} | {r}", b.to_text())).into_bytes());
    }
    e.sections.retain(|s| s.name != "fluid.fall_back_uncounted");
    e
}

/// The file `name` on the processor, on one card, on the card and then the processor, and (`blocks`) on two cards.
fn everywhere(name: &str, blocks: bool) {
    if no_device(name) {
        return;
    }
    everywhere_with(name, files().into_iter().find(|f| f.name == name).unwrap(), blocks);
}

fn everywhere_with(name: &str, f: File, blocks: bool) {
    let dir = scratch(&format!("outer_edge_card_{name}"));
    let go = |tag: &str, first: Option<&str>, text: &str| {
        let out = dir.join(tag);
        if let Some(first) = first {
            run(first, &out, gpu_options(), Some(2));
        }
        let log = run(text, &out, gpu_options(), None);
        assert_eq!(first.is_some(), log.iter().any(|l| l.contains("resuming at step 2 ")), "{name}, {tag}: {log:?}");
        (Ended::read(&out), log)
    };
    let card = on_gpu(&f.text);
    let cpu = go("processor", None, &f.text).0;
    assert!(cpu.state(f.state).iter().all(|v| v.is_finite()));
    let others = [("card", go("card", None, &card).0), ("card, then processor", go("card_processor", Some(&card), &f.text).0)];
    for (what, e) in &others {
        let c = assert_same(&format!("{name}: processor against {what}"), &cpu, e);
        println!("{name}: {what}: {} rows and {} values of the state equal the processor's", c.rows, c.values);
    }
    let has = roemer_gpu::device::card_count();
    if blocks && has < 2 {
        println!("{name}: two cards skipped: {has} of 2 cards");
    }
    if blocks && has >= 2 {
        let (e, log) = go("two_cards", None, &two_cards(&f.text));
        let line = log.iter().find(|l| l.contains("blocks (on each card)")).unwrap_or_else(|| panic!("{name}: {log:?}"));
        assert!(line.contains(": 2 card") && !line.contains("+ 0)"), "{line}");
        let c = assert_same(&format!("{name}: processor against two cards"), &without_fall_back(cpu), &without_fall_back(e));
        println!("{name}: two cards: {} rows and {} values of the state equal the processor's", c.rows, c.values);
    }
    let _ = std::fs::remove_dir_all(&dir);
}

macro_rules! on_two_cards_too {
    ($($name:ident),* $(,)?) => { $( #[test] fn $name() { everywhere(stringify!($name), true); } )* };
}
on_two_cards_too!(hole, chains, adaptive, boson_star, star_mc, star_minmod, star_magnetised);

macro_rules! cubed {
    ($($test:ident $name:literal $blocks:literal),* $(,)?) => {
        $( #[test] fn $test() {
            if !no_device(stringify!($test)) {
                everywhere_with(stringify!($test), files_cubed().into_iter().find(|f| f.name == $name).unwrap(), $blocks);
            }
        } )*
    };
}
cubed!(cubed_hole "hole" true, cubed_boson_star "boson_star" true, cubed_star_mc "star_mc" true, cubed_star_on_one_level "star_on_one_level" false);

#[test]
fn star_on_one_level() {
    everywhere("star_on_one_level", false);
}

/// A star on two levels with RAM expansion, every box in host memory between its steps.
#[test]
fn a_star_with_ram_expansion() {
    star_with_ram_expansion("outer_edge_ram_expansion", files());
}

#[test]
fn a_star_with_ram_expansion_and_another_fall_off() {
    star_with_ram_expansion("fall_off_ram_expansion", files_cubed());
}

fn star_with_ram_expansion(name: &str, files: Vec<File>) {
    use roemer_core::run::residency::{fluid_bytes, least_budget, plan, FluidPhysics};
    if no_device("a star with RAM expansion") {
        return;
    }
    let f = files.into_iter().find(|f| f.name == "star_mc").unwrap();
    let ph = FluidPhysics { cowling: false, reflux: true, mhd: false, table: false, leakage: false, m1: false, fourth: false };
    let (bytes, shared) = fluid_bytes(&vec![vec![(17, 0)], vec![(17, 0)]], &ph);
    let least = least_budget(&bytes, shared) / 2;
    assert!(plan(&bytes, shared, least).resident.iter().flatten().all(|r| !r));
    let dir = scratch(name);
    let text = format!("{}ram_expansion = true\nmemory_budget_gb = {:?}\n", on_gpu(&f.text), least as f64 / 1e9);
    run(&f.text, &dir.join("processor"), gpu_options(), None);
    let log = run(&text, &dir.join("card"), gpu_options(), None);
    assert!(log.iter().any(|l| l.contains("RAM expansion:") && l.contains("levels 1–2 in host memory")), "{log:?}");
    assert_same("a star with RAM expansion", &Ended::read(&dir.join("processor")), &Ended::read(&dir.join("card")));
    let _ = std::fs::remove_dir_all(&dir);
}
