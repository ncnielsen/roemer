//! Run files with `[device] ram_expansion = true` against the processor, in every bit of the output and of the state at the end (X4, X5 and
//! X10 of `plan_ram_expansion_1.0.md`): the boxes in main memory, and some of them on the card, and
//! stopped with the key and resumed without it, on the card and on the processor, and the other way round. What the run says of its plan is
//! what `roemer check` says.
//!
//! In emulation, what the card holds and nobody has written is NaN, so a plane that was read too early shows.
//!
//! `cargo test --release -p roemer-gpu --features emulate --test ram_expansion_on_the_card`

#[path = "../../solver/tests/common/equality.rs"]
mod equality;
#[path = "../../solver/tests/common/imposed.rs"]
mod imposed;

use equality::{assert_same, on_gpu, scratch, Ended};
use imposed::{files, run};
use roemer_core::run::registry::Registry;
use roemer_core::run::runfile::parse;
use roemer_gpu::gpu_options;
use roemer_gpu::multi::run::check;

fn no_device(test: &str) -> bool {
    let none = !roemer_gpu::gpu_available();
    if none {
        println!("{test} skipped: no GPU device");
    }
    none
}

fn expanded(text: &str, budget_mb: f64) -> String {
    format!("{}ram_expansion = true\nmemory_budget_gb = {:?}\n", on_gpu(text), budget_mb / 1e3)
}

fn check_lines(text: &str) -> Vec<String> {
    check(&parse(text).unwrap(), Registry::builtin()).unwrap()
}

/// The number of MB after `words` in the lines.
fn megabytes_after(lines: &[String], words: &str) -> f64 {
    let rest = lines.iter().find_map(|l| l.split_once(words)).unwrap_or_else(|| panic!("no '{words}' in {lines:?}")).1;
    rest.trim_start().split(" MB").next().unwrap().parse().unwrap_or_else(|e| panic!("{e}: {rest}"))
}

/// The least that the run takes of the card, a little above for the rounding, and a budget between that and all of it.
fn budgets(text: &str) -> [f64; 2] {
    let least = 1.02 * megabytes_after(&check_lines(&expanded(text, 1e-3)), "RAM expansion needs at least");
    let whole = megabytes_after(&check_lines(&on_gpu(text)), "memory of the card:");
    assert!(least < whole, "{least} MB in windows, {whole} MB whole");
    [least, least + 0.7 * (whole - least)]
}

/// The plan at the start as `roemer check` tells it.
fn plan_of(text: &str) -> String {
    let lines = check_lines(text);
    let line = lines.iter().find(|l| l.starts_with("at the start: RAM expansion")).unwrap_or_else(|| panic!("{lines:?}"));
    line.trim_start_matches("at the start: ").split("; main memory in all").next().unwrap().to_string()
}

fn everywhere(name: &str) {
    if no_device(name) {
        return;
    }
    let mut f = files().into_iter().find(|f| f.name == name).unwrap();
    if name == "cosmology" {
        // (a box of 16³ is on the card whole with less than its windows would take)
        for (from, to) in [("points = 16", "points = 40"), ("spacing = 0.39269908169872414", "spacing = 0.15707963267948966")] {
            assert!(f.text.contains(from));
            f.text = f.text.replace(from, to);
        }
    }
    let dir = scratch(&format!("ram_expansion_{name}"));
    let go = |tag: &str, first: Option<&str>, text: &str| {
        let out = dir.join(tag);
        if let Some(first) = first {
            run(first, &out, gpu_options(), Some(2));
        }
        let log = run(text, &out, gpu_options(), None);
        assert_eq!(first.is_some(), log.iter().any(|l| l.contains("resuming at step 2 ")), "{name}, {tag}: {log:?}");
        (Ended::read(&out), log)
    };
    let cpu = go("processor", None, &f.text).0;
    // (an adaptive grid grows after the start)
    let grows = if name == "adaptive" { 2.0 } else { 1.0 };
    let [least, some] = budgets(&f.text).map(|b| expanded(&f.text, grows * b));
    let card = on_gpu(&f.text);
    let runs = [
        ("least", None, &least),
        ("some boxes on the card", None, &some),
        ("with the key, then without", Some(&least), &card),
        ("without the key, then with it", Some(&card), &least),
        ("with the key, then the processor", Some(&least), &f.text),
    ];
    for (k, (what, first, text)) in runs.into_iter().enumerate() {
        let (e, log) = go(&k.to_string(), first.map(|t| t.as_str()), text);
        if text.contains("ram_expansion") {
            let plan = plan_of(text);
            assert!(!plan.contains("not needed"), "{plan}");
            // (a resumed run and an adaptive grid may have other boxes than the file)
            assert!(log.iter().any(|l| if first.is_none() && name != "adaptive" { l.contains(&plan) } else { l.contains("RAM expansion:") }), "{name}, {what}: no '{plan}' in {log:?}");
            println!("{name}, {what}: {plan}");
        }
        let c = assert_same(&format!("{name}: processor against RAM expansion, {what}"), &cpu, &e);
        println!("{name}, {what}: {} rows and {} values of the state equal the processor's", c.rows, c.values);
    }
    let _ = std::fs::remove_dir_all(&dir);
}

macro_rules! run_files {
    ($($name:ident),* $(,)?) => { $( #[test] fn $name() { everywhere(stringify!($name)); } )* };
}
run_files!(hole, chains, adaptive, boson_star, cosmology);

/// X10: what does not take the key says so before the initial data, by name.
#[test]
fn refused_by_name() {
    let star = files().into_iter().find(|f| f.name == "star_on_one_level").unwrap();
    let e = parse(&expanded(&star.text, 100.0)).and_then(|rf| roemer_core::run::runner::validate(&rf)).expect_err("a star on one level").to_string();
    assert!(e.contains("ram_expansion does not take stars on one level"), "{e}");
    if no_device("a budget too small") {
        return;
    }
    let hole = files().into_iter().find(|f| f.name == "hole").unwrap();
    let dir = scratch("ram_expansion_refused");
    let mut log = Vec::new();
    let rf = parse(&expanded(&hole.text, 1e-3)).unwrap();
    let e = roemer_core::run::runner::run_with(&rf, "x", &dir, &[], &gpu_options(), |l| log.push(l.to_string())).map(|_| ()).expect_err("a budget too small").to_string();
    assert!(e.contains("RAM expansion needs at least") && e.contains("the budget is"), "{e}");
    let _ = std::fs::remove_dir_all(&dir);
}
