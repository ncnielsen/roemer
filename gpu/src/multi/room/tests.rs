//! V-a and V-c of `plan_multi_gpu.md` (4u).

use super::super::cuts::Cuts;
use super::super::layout::LevelPlan;
use super::*;
use roemer_core::run::runfile::parse;

fn hole(x: f64, mass: f64) -> String {
    format!("[[initial_data.puncture]]\nbare_mass = {mass:?}\nposition = [{x:?}, 0.05, 0.05]\n")
}

/// The binary that was refused: 62.3 M points.
fn large(device: &str) -> RunFile {
    binary(233, 145, device)
}

/// Its boxes with so many points per side: the common ones, those around each hole.
fn binary(points: usize, chain: usize, device: &str) -> RunFile {
    let text = format!("format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 1.0\npoints = {points}\nlevels = 7\n[grid.chains]\nfirst_level = 4\npoints = {chain}\n[initial_data]\nkind = \"punctures\"\n{}{}[gauge]\ninitial = \"pre_collapsed\"\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n[device]\nkind = \"gpu\"\n{device}", hole(-20.0, 0.5), hole(20.0, 0.5));
    parse(&text).unwrap()
}

/// V-a: the second computer needs the cable's buffers only, whatever the first one needs.
#[test]
fn the_second_computer_needs_its_buffers_only() {
    let boxes = boxes_at(&Registry::builtin().box_layouts(&large("")).unwrap()[0].1, Default::default());
    let points: usize = boxes.iter().flatten().map(|b| b.n.pow(3)).sum();
    assert_eq!((points + 50_000) / 100_000, 623);
    let mut m = Machine::of_saved(22, 2);
    let mut set = m.as_set();
    set.cards[1].computer = 1;
    set.links = Machine::saved().set.links;
    let names: Vec<_> = set.cards.iter().map(|c| (c.computer, c.name.clone().unwrap())).collect();
    m = Machine::complete(22, &names, &[Layer::new("a test", set)]).unwrap();
    // (each level's boxes cut across, one half on each card: more borders than a plan has)
    let halves = boxes.iter().map(|b| LevelPlan::on_cards(b.clone(), b.iter().map(|b| Cuts::in_pieces(b.n, [2, 1, 1])).collect(), |own| (0..own.len()).map(|k| k % 2).collect())).collect();
    let plan = planner::Plan { levels: halves, bytes: vec![0; 2], too_small: None };
    let first = first_needs(&boxes, &plan, 22);
    let [none, all] = [0, first].map(|first| planner::processor_bytes(&plan, &m, first));
    println!("the first needs {}, the second {}", size(all[0]), size(all[1]));
    assert_eq!(all[1], none[1]);
    assert!(all[1] < 500_000_000 && all[1] >= link::most_buffered() && all[0] == first + none[0]);
}

/// V-e: `roemer check` says for the refused binary, for a smaller one that fits in blocks only and for a grid of 289³ points what is needed and
/// what is free, on one card and on two computers, and warns where that is too little.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[test]
fn check_says_what_is_needed_and_free() {
    let check = |rf: &RunFile| {
        let lines = super::super::run::check(rf, Registry::builtin()).unwrap();
        lines.iter().for_each(|l| println!("  {l}"));
        lines
    };
    let has = |lines: &[String], parts: &[&str]| assert!(lines.iter().any(|l| parts.iter().all(|p| l.contains(p))), "no line with {parts:?}");
    println!("the binary on one card:");
    let lines = check(&large(""));
    has(&lines, &["memory of the card: 56.56 GB", "at the start", "once the boxes have merged", "24.00 GB are free (measured)"]);
    has(&lines, &["warning: not enough GPU memory: the run needs 56.56 GB", "at the start", "stops before the initial data"]);
    println!("a smaller one on one card:");
    has(&check(&binary(181, 109, "")), &["warning: not enough GPU memory: the run needs 25.62 GB of the card at the start and 24.00 GB are free (measured); with [device] block_points = 181 it needs about 13.85 GB", "roemer run stops before the initial data"]);
    println!("289³ on one card:");
    let grid = parse(&format!("format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.5\npoints = 289\n[initial_data]\nkind = \"punctures\"\n{}[gauge]\ninitial = \"pre_collapsed\"\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n[device]\nkind = \"gpu\"\n", hole(0.05, 1.0))).unwrap();
    let lines = check(&grid);
    has(&lines, &["memory of the card: 17.27 GB", "24.00 GB are free (measured)"]);
    assert!(!lines.iter().any(|l| l.contains("not enough")));
    println!("the binary on two computers:");
    let mut rf = large("computers = [\"192.168.1.2:4040\"]\n");
    let mut lines = check(&rf);
    has(&lines, &["memory of the processors: ", "on this computer; ", "MB on the other one, for the cable's buffers and the lists of what travels, which is not asked what it has free"]);
    println!("the same, the memory of both computers given (so that this one's own does not matter):");
    rf = large("computers = [\"192.168.1.2:4040\"]\n[[device.machine.computer]]\nfree_memory_gb = 64.0\n[[device.machine.computer]]\nfree_memory_gb = 0.1\n");
    lines = check(&rf);
    has(&lines, &["warning: not enough processor memory on the other computer: the run needs ", "100.0 MB are free"]);
}

/// V-c: the estimate for one card against the most that the emulated card holds in a run of two steps, within 2 %.
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[test]
fn one_card_holds_what_is_estimated() {
    use crate::device::{card_bytes, reset_device_peak};
    const EVOLVED: &str = "[evolution.damping]\nkappa1 = 0.02\n";
    let holes = |x: f64| format!("system = \"vacuum\"\n[grid]\nspacing = 0.8\npoints = 41\nlevels = 3\n[grid.chains]\nfirst_level = 3\npoints = 21\ncommon_points = 41\n[initial_data]\nkind = \"punctures\"\n{}{}[gauge]\ninitial = \"pre_collapsed\"\neta = 2.0\n[evolution]\nt_end = 0.4\n", hole(-x, 0.5), hole(x, 0.5)) + EVOLVED;
    let star = |rest: &str| format!("system = \"fluid\"\n[grid]\nspacing = 0.8\npoints = 33\n[initial_data]\nkind = \"tov\"\nk = 100.0\nrho_c = 1.28e-3\n[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n[fluid.atmosphere]\nrho_atm = 1e-10\n[evolution]\nt_end = 0.4\n{rest}");
    let cases = [
        ("a tree with its boxes apart", holes(2.4)),
        ("a tree with its boxes merged", holes(1.2)),
        ("a periodic grid", format!("system = \"vacuum\"\n[grid]\nspacing = 0.8\npoints = 33\n[boundary]\nkind = \"periodic\"\n[initial_data]\nkind = \"punctures\"\n{}[gauge]\ninitial = \"pre_collapsed\"\neta = 2.0\n[evolution]\nt_end = 0.4\n", hole(0.05, 0.5)) + EVOLVED),
        ("a universe", String::from("system = \"cosmology\"\n[grid]\npoints = 32\nspacing = 0.2\n[boundary]\nkind = \"periodic\"\n[initial_data]\nkind = \"flrw\"\nh0 = 1.0\n[evolution]\nt_end = 6.0\n") + EVOLVED),
        ("a star", star(&format!("{EVOLVED}[gauge]\neta = 2.0\n"))),
        ("a star on a fixed spacetime", star("cowling = true\n")),
    ];
    for (name, body) in cases {
        let rf = parse(&format!("format = 4\ndefaults = \"0.16\"\n{body}[device]\nkind = \"gpu\"\n")).unwrap_or_else(|e| panic!("{name}: {e}"));
        let need = on_one_card(&rf, Registry::builtin()).unwrap()[0].1;
        let dir = std::env::temp_dir().join(format!("nr_room_{}", std::process::id()));
        reset_device_peak();
        let before = card_bytes(0).0;
        roemer_core::run::runner::run_with(&rf, "x", &dir, &[], &crate::gpu_options().stop_after_steps(Some(2)), |_| ()).unwrap_or_else(|e| panic!("{name}: {e}"));
        let _ = std::fs::remove_dir_all(&dir);
        let held = card_bytes(0).1 - before;
        println!("V-c {name}: {} estimated, {} held, {:+.2} %", size(need), size(held), 100.0 * (need as f64 / held as f64 - 1.0));
        assert!((need as f64 / held as f64 - 1.0).abs() < 0.02, "{name}: {need} and {held}");
    }
}

/// `roemer check` counts the lists of the points that the parents take (`[evolution] join_uncopied`) where a run is in blocks: ten levels about one
/// hole that fit a card of 24 GB so, but not in one piece. The card holds what it says (`multi::tests::join_edges`).
#[cfg(all(feature = "emulate", not(feature = "hip")))]
#[test]
fn check_counts_what_the_parents_take() {
    let told = |keys: &str, device: &str| {
        let text = format!("format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 4.0\npoints = 129\nlevels = 10\n[grid.chains]\nfirst_level = 10\npoints = 225\n[initial_data]\nkind = \"punctures\"\n{}[gauge]\ninitial = \"pre_collapsed\"\neta = 1.0\n[evolution]\nt_end = 1.0\nformulation = \"bssn\"\n{keys}[device]\nkind = \"gpu\"\n{device}", hole(0.05, 1.0));
        let rf = parse(&text).unwrap();
        let (_, boxes) = Registry::builtin().box_layouts(&rf).unwrap().swap_remove(0);
        let boxes = boxes_of(&boxes, &rf);
        assert!(boxes.iter().flatten().all(|b| (b.join, b.edges) == (rf.evolution.join_order, rf.evolution.join_edges)));
        let (o, m) = (Options { block_points: Some(225), ..Options::default() }, Machine::of_saved(22, 1));
        let levels = planner::plan(&boxes, &o, &m, true).unwrap().levels;
        let bytes = super::super::memory::bytes(&levels, 22, true, 1).unwrap()[0];
        let lines = super::super::run::check(&rf, Registry::builtin()).unwrap();
        println!("{keys:?}, {device:?}: {} by the lists", size(bytes));
        lines.iter().for_each(|l| println!("  {l}"));
        (bytes, lines)
    };
    let card = "gpus = 1\nblock_points = 225\n[[device.machine.card]]\nfree_memory_gb = 24\nlaunch_us = 83\npoint_ns = 13.7\nhalo_point_ns = 2.2\nband_point_ns = 20.6\n";
    let whole = told("", "").1;
    assert!(whole.iter().any(|l| l.contains("warning: not enough GPU memory")), "{whole:?}");
    let [none, uncopied, six, all] = ["", "join_uncopied = 0\n", "join_order = 6\n", "join_order = 6\njoin_uncopied = 0\njoin_refill = true\n"].map(|k| told(k, card));
    assert!(none.0 < uncopied.0 && none.0 < six.0 && six.0 < all.0 && all.0 < none.0 + none.0 / 50);
    for (bytes, lines) in [&none, &uncopied, &six, &all] {
        assert!(lines.iter().any(|l| l.contains("on 1 card at the start") && l.contains(&size(*bytes))) && !lines.iter().any(|l| l.contains("stops there")), "{}: {lines:?}", size(*bytes));
    }
}
