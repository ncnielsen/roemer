//! The Sommerfeld condition alone at the outer edge (`[boundary] kind = "sommerfeld"`: the coarsest grid's power is None) in
//! blocks on several cards, and the interior's rate with another power: identical, in every bit, to one card and to the processor, and other than by default. (Run files,
//! stars too: `tests/outer_edge_on_the_card.rs`; two computers: `tests/golden_computers.rs`.)

use super::*;
use roemer_core::run::runfile::parse;

/// GM3's tree, vacuum and Maxwell.
#[test]
fn a_tree_with_the_plain_edge_matches_one_card() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    a_tree_matches_one_card(None);
}

/// The same with the interior's rate falling off as 1/r³.
#[test]
fn a_tree_with_another_fall_off_matches_one_card() {
    if !gpu_available() {
        println!("skipped: no GPU device");
        return;
    }
    a_tree_matches_one_card(Some(3.0));
}

fn a_tree_matches_one_card(power: Option<f64>) {
    let (steps, params) = (2, Z4cParams::default());
    for (name, matter) in [("vacuum", None), ("Maxwell", Some(Arc::new(Maxwell) as Arc<dyn Matter>))] {
        let start = || {
            let mut t = two_chains(matter.clone());
            t.levels[0][0].grid.set_radpower(power);
            t
        };
        let (mut cpu, mut other, mut mirror) = (start(), two_chains(matter.clone()), start());
        let mut one = GpuRefinedTree::new(&mirror).unwrap();
        for _ in 0..steps {
            cpu.step(0.2, &params, 0.1);
            other.step(0.2, &params, 0.1);
            one.step(0.2, &params, 0.1).unwrap();
        }
        one.download_into(&mut mirror).unwrap();
        assert_eq!(trees_differ(&cpu, &mirror).0, 0, "{name}: one card and the processor");
        let (changed, total) = trees_differ(&cpu, &other);
        assert!(changed > 0, "{name}: the condition changed nothing");
        for (k, options, how) in [(2, about(8, 0), "blocks of about 8, in order"), (3, about(8, 2), "blocks of about 8, scattered"), (2, Options::default(), "the chosen cuts")] {
            let mut out = start();
            let Some(mut b) = blocked_tree(&out, k, options) else { continue };
            for _ in 0..steps {
                b.step(0.2, &params, 0.1).unwrap();
            }
            b.download_into(&mut out).unwrap();
            let d = trees_differ(&cpu, &out).0;
            println!("the edge with {power:?}, {name}: {k} cards, {how}: {d} of {total} values differ (the condition changed {changed})");
            assert_eq!(d, 0);
        }
    }
}

/// What a run file's outer edge asks of the cards' memory: weights with the interior's rate, none without.
#[test]
fn the_memory_follows_the_run_files_edge() {
    let text = |key: &str| format!("format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = 1.25\npoints = 17\nlevels = 2\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\nk = 100.0\n[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n[fluid.atmosphere]\nrho_atm = 1e-10\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.25\n[evolution.damping]\nkappa1 = 0.02\n{key}");
    for (key, weights) in [("", true), ("[boundary]\nkind = \"interior_rate\"\n", true), ("[boundary]\nfall_off = 3.0\n", true), ("[boundary]\nkind = \"sommerfeld\"\n", false)] {
        let rf = parse(&text(key)).unwrap();
        assert_eq!((run::fall_off(&rf), run::star_physics(&rf).unwrap().newrad), (weights, weights), "{key}");
    }
}
