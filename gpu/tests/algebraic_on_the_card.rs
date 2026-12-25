//! Run files with `[evolution] impose_algebraic_constraints = true` on the GPU against the processor, in every bit of the output and of the
//! state at the end: every file of `solver/tests/common/imposed.rs` on one card, stopped on one device and resumed on the other, and where
//! the runner has it, on two cards in small blocks; a star with RAM expansion. (Two computers: `golden_computers.rs`.) On the processor
//! `algebraic_runs.rs` shows that both constraints hold and that the key changes the runs.
//!
//! In emulation, halos and bands that have not been filled are NaN, so a block that read one after the operation would show it.
//!
//! `cargo test --release -p numerical-relativity-gpu --features emulate --test algebraic_on_the_card`

#[path = "../../solver/tests/common/equality.rs"]
mod equality;
#[path = "../../solver/tests/common/imposed.rs"]
mod imposed;

use equality::{assert_same, on_gpu, scratch, Ended};
use imposed::{assert_holds, files, run, File};
use numerical_relativity::hydro::fluid_budget::FluidBudget;
use numerical_relativity::run::checkpoint::Payload;
use numerical_relativity_gpu::gpu_options;

fn no_device(test: &str) -> bool {
    let none = !numerical_relativity_gpu::gpu_available();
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

/// `f` on the processor, on one card, on the card and then the processor, and (`blocks`) on two cards.
fn everywhere(name: &str, blocks: bool) {
    everywhere_with(name, name, blocks, |f| f)
}

/// [`everywhere`] for the file `name` changed by `change`; `tag` names the run.
fn everywhere_with(tag: &str, name: &str, blocks: bool, change: impl Fn(File) -> File) {
    if no_device(tag) {
        return;
    }
    let f = change(files().into_iter().find(|f| f.name == name).unwrap());
    let name = tag;
    let dir = scratch(&format!("imposed_card_{name}"));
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
    if f.text.contains(imposed::KEY) {
        assert_holds(&f, &cpu);
    }
    let others = [("card", go("card", None, &card).0), ("card, then processor", go("card_processor", Some(&card), &f.text).0)];
    for (what, e) in &others {
        let c = assert_same(&format!("{name}: processor against {what}"), &cpu, e);
        println!("{name}: {what}: {} rows and {} values of the state equal the processor's", c.rows, c.values);
    }
    let has = numerical_relativity_gpu::device::card_count();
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
on_two_cards_too!(hole, chains, adaptive, boson_star, star_mc, star_minmod, star_magnetised, cosmology);

/// Together with the constraint damping κ₁/α.
#[test]
fn hole_with_damping_divided_by_the_lapse() {
    everywhere_with("hole_with_damping_divided_by_the_lapse", "hole", true, File::with_damping_divided_by_the_lapse);
}

#[test]
fn star_on_one_level() {
    everywhere("star_on_one_level", false);
}

/// `[evolution] ricci_gamma = "from-metric"` instead, in Z4c: marks P4, P5 and P9 of `verification/published-ricci/PLAN.md`.
macro_rules! with_the_metrics_gamma {
    ($($test:ident: $name:literal, $blocks:literal);* $(;)?) => { $( #[test] fn $test() { everywhere_with(stringify!($test), $name, $blocks, File::with_the_metrics_gamma); } )* };
}
with_the_metrics_gamma! {
    metrics_gamma_hole: "hole", true;
    metrics_gamma_chains: "chains", true;
    metrics_gamma_adaptive: "adaptive", true;
    metrics_gamma_boson_star: "boson_star", true;
    metrics_gamma_star_on_one_level: "star_on_one_level", false;
    metrics_gamma_star: "star_mc", true;
    metrics_gamma_star_magnetised: "star_magnetised", true;
    metrics_gamma_cosmology: "cosmology", true;
}

/// A star on two levels with RAM expansion, every box in host memory between its steps.
#[test]
fn a_star_with_ram_expansion() {
    with_ram_expansion("imposed_ram_expansion", |f| f);
    with_ram_expansion("metrics_gamma_ram_expansion", File::with_the_metrics_gamma);
}

fn with_ram_expansion(tag: &str, change: impl Fn(File) -> File) {
    use numerical_relativity::run::residency::{fluid_bytes, least_budget, plan, FluidPhysics};
    if no_device("a star with RAM expansion") {
        return;
    }
    let f = change(files().into_iter().find(|f| f.name == "star_mc").unwrap());
    let ph = FluidPhysics { cowling: false, reflux: true, mhd: false, table: false, leakage: false, m1: false };
    let (bytes, shared) = fluid_bytes(&vec![vec![(17, 0)], vec![(17, 0)]], &ph);
    let least = least_budget(&bytes, shared) / 2;
    assert!(plan(&bytes, shared, least).resident.iter().flatten().all(|r| !r));
    let dir = scratch(tag);
    let text = format!("{}ram_expansion = \"auto\"\nmemory_budget_gb = {:?}\n", on_gpu(&f.text), least as f64 / 1e9);
    run(&f.text, &dir.join("processor"), gpu_options(), None);
    let log = run(&text, &dir.join("card"), gpu_options(), None);
    assert!(log.iter().any(|l| l.contains("RAM expansion:") && l.contains("levels 1–2 in host memory")), "{log:?}");
    assert_same("a star with RAM expansion", &Ended::read(&dir.join("processor")), &Ended::read(&dir.join("card")));
    let _ = std::fs::remove_dir_all(&dir);
}
