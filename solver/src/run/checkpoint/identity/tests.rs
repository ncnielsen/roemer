//! Tests of the identity: which settings are in it, what a run may go on from and what it may branch from.

use super::*;

const STAR: &str = "format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = 1.0\npoints = 25\nlevels = 2\n[grid.follow]\nbody = 1\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\nk = 100.0\n[fluid]\n[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n[fluid.atmosphere]\nrho_atm = 1e-10\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.5\n[evolution.damping]\nkappa1 = 0.02\n[[observe]]\nkind = \"fluid\"\nevery = 0.25\n[[observe]]\nkind = \"tracers\"\nevery = 0.5\ncount = 4\n";

fn id(text: &str) -> Identity {
    crate::run::runfile::parse_with(text, &crate::run::registry::for_tests()).unwrap_or_else(|e| panic!("{e}\n{text}")).identity
}

/// The text of a refined star, exactly. (It is a format: a change here means that no older checkpoint is taken up, so it must be deliberate.)
#[test]
fn the_text_of_a_star() {
    let i = id(STAR);
    let want = include_str!("star.txt");
    assert_eq!(i.text(), want, "\n{}", i.text());
    assert_eq!(i.observers, ["kind = \"fluid\", name = \"fluid\", every = 0.25", "kind = \"tracers\", name = \"tracers\", every = 0.5, count = 4, rho_min = the default (100 rho_atm by rest mass, none on a lattice), integrate_every_steps = 1, unbound = \"bernoulli\""], "{:?}", i.observers);
}

/// A checkpoint that was written before `[boundary] fall_off` existed goes on with its default and with no other value.
#[test]
fn a_checkpoint_without_the_fall_off_goes_on_with_the_default() {
    let now = id(STAR);
    let mut old = now.clone();
    old.settings.retain(|(k, _)| k != "[boundary] fall_off");
    assert_eq!(old.settings.len() + 1, now.settings.len());
    now.may_resume(&old, "a.ckpt").unwrap();
    assert!(now.same_run(&old) && old.same_run(&now));
    let other = id(&with("boundary", "fall_off = 3.0"));
    let e = other.may_resume(&old, "a.ckpt").unwrap_err();
    assert!(e.contains("[boundary] fall_off was not there and is 3.0"), "{e}");
    other.may_branch(&old).unwrap();
    assert!(!other.same_run(&old));
}

/// `STAR` with `lines` in its table `[at]`.
fn with(at: &str, lines: &str) -> String {
    let head = format!("[{at}]\n");
    if STAR.contains(&head) { STAR.replacen(&head, &format!("{head}{lines}\n"), 1) } else { format!("{STAR}{head}{lines}\n") }
}

/// The device and what is kept are not in the identity; with other numerics or observers a run does not go on from a checkpoint, and may
/// branch from it; with another grid, data or equations it may do neither.
#[test]
fn what_a_run_may_go_on_from() {
    let base = id(STAR);
    base.may_resume(&base, "a.ckpt").unwrap();
    for text in [with("device", "kind = \"gpu\""), with("checkpoint", "minutes = 3\nkeep_last = true"), with("evolution", "courant = 0.25"), with("fluid", "riemann = \"hlle\"")] {
        assert_eq!(id(&text), base, "{text}");
    }
    let numerics = [
        (STAR.replace("t_end = 1.5", "t_end = 3.0"), "[evolution] t_end was 1.5 and is 3.0"),
        (with("evolution", "courant = 0.2"), "[evolution] courant was 0.25 and is 0.2"),
        (with("evolution", "dissipation = 0.3"), "[evolution] dissipation"),
        (with("evolution", "dissipation_shift_weight = 2.5"), "[evolution] dissipation_shift_weight"),
        (with("evolution", "impose_algebraic_constraints = true"), "[evolution] impose_algebraic_constraints"),
        (with("evolution", "dissipation_weight = \"sqrt_chi\""), "[evolution] dissipation_weight"),
        (with("boundary", "kind = \"sommerfeld\""), "[boundary] kind"),
        (with("boundary", "fall_off = 3.0"), "[boundary] fall_off"),
        (with("fluid", "riemann = \"hllc\""), "[fluid] riemann"),
        (with("fluid", "excision_lapse = 0.3"), "[fluid] excision_lapse"),
        (with("fluid.atmosphere", "threshold = 10.0"), "[fluid.atmosphere] threshold"),
        (STAR.replace("eta = 2.0", "eta = 1.0"), "[gauge] eta was 2.0 and is 1.0"),
        (STAR.replace("count = 4", "count = 5"), "[[observe 2]] was {"),
    ];
    for (text, what) in &numerics {
        let i = id(text);
        let e = i.may_resume(&base, "out/a.ckpt").unwrap_err();
        assert!(e.starts_with("out/a.ckpt: a checkpoint of another run: ") && e.contains(what) && e.contains("roemer run --from out/a.ckpt"), "{what}: {e}");
        i.may_branch(&base).unwrap();
    }
    let state = [
        (STAR.replace("points = 25", "points = 29"), "[grid] points was 25 and is 29"),
        (with("grid", "centre = [1.0, 0.0, 0.0]"), "[grid] centre"),
        (STAR.replace("rho_c = 1.28e-3", "rho_c = 1.3e-3"), "[initial_data] rho_c was 0.00128 and is 0.0013"),
        (STAR.replace("gamma = 2.0", "gamma = 1.9"), "[fluid.eos] gamma"),
        (with("fluid.magnetic", "b_max = 1e-4"), "[fluid.magnetic]"),
        // (other ghost cells)
        (with("fluid", "reconstruction = \"wenoz\""), "[fluid] reconstruction"),
    ];
    for (text, what) in &state {
        let i = id(text);
        for e in [i.may_branch(&base).unwrap_err(), i.may_resume(&base, "a.ckpt").unwrap_err()] {
            assert!(e.contains(what) && !e.contains("--from"), "{what}: {e}");
        }
    }
    // the higher-order reconstructions have the same ghost cells
    id(&with("fluid", "reconstruction = \"ppm\"")).may_branch(&id(&with("fluid", "reconstruction = \"wenoz\""))).unwrap();
}

/// Equal settings give an equal identity whatever their layout in the file (the order, comments, how a number is written).
#[test]
fn the_text_does_not_depend_on_the_layout() {
    let b = "# a comment\ndefaults = \"0.16\"\nsystem = \"fluid\"\nformat = 4\n[evolution]\ndamping = { kappa1 = 2e-2 }\nt_end = 15e-1\n[initial_data]\nk = 100\nrho_c = 0.00128\nkind = \"tov\"\n[gauge]\neta = 2\n[grid]\nfollow = { body = 1 }\nlevels = 2\npoints = 25\nspacing = 1\n[fluid.atmosphere]\nrho_atm = 1.0e-10\n[fluid.eos]\ngamma = 2\nkind = \"gamma_law\"\n[[observe]]\nevery = 0.25\nkind = \"fluid\"\n[[observe]]\ncount = 4\nevery = 0.5\nkind = \"tracers\"\n";
    assert_eq!(id(STAR), id(b));
}

/// An output holds the identity of its run.
#[test]
fn an_output_says_whose_it_is() {
    let mut i = id(STAR);
    i.inputs.push(Input { key: "[fluid.eos] table".into(), path: "eos/table.h5".into(), bytes: 7, sha256: "cd".repeat(32) });
    let mut out = crate::run::output::RunOutput::new();
    assert_eq!(Identity::noted(&out), None);
    i.note(&mut out);
    let back = Identity::noted(&out).unwrap();
    assert_eq!(back, i);
    // elsewhere it is the same run, with other contents not
    let mut moved = i.clone();
    moved.inputs[0].path = "/data/table.h5".into();
    assert!(moved.same_run(&back));
    moved.inputs[0].sha256 = "ce".repeat(32);
    assert!(!moved.same_run(&back));
}

/// The header's tables read back, as in a checkpoint.
#[test]
fn header_round_trip() {
    let mut i = id(STAR);
    i.inputs.push(Input { key: "[initial_data] file".into(), path: "data/bns \"1\".lorene".into(), bytes: 12345, sha256: "ab".repeat(32) });
    let (a, b) = i.to_header();
    let mut h = toml::Table::new();
    h.insert("identity".into(), a.into());
    h.insert("inputs".into(), b.into());
    let back: toml::Table = toml::to_string(&h).unwrap().parse().unwrap();
    assert_eq!(Identity::from_header(back["identity"].as_table().unwrap(), back["inputs"].as_table()).unwrap(), i);
    assert_eq!(back["identity"]["version"].as_integer(), Some(VERSION));
}

/// An input file with other contents is named, for a run that goes on and for a branch.
#[test]
fn a_changed_input_file_is_named() {
    let dir = std::env::temp_dir().join(format!("roemer_identity_inputs_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let values = dir.join("values.bin");
    std::fs::write(&values, b"some values").unwrap();
    let text = "format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = 2.0\npoints = 9\n[initial_data]\nkind = \"lorene\"\nfile = \"values.bin\"\n[fluid.eos]\nkind = \"from_data\"\n[fluid.atmosphere]\nrho_atm = 1e-10\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n";
    let r = crate::run::runfile::parse_in(text, &dir, crate::run::registry::Registry::builtin()).unwrap();
    let a = Identity::of(&r).unwrap();
    assert_eq!((a.inputs.len(), a.inputs[0].bytes, a.inputs[0].key.as_str()), (1, 11, "[initial_data] file"));
    assert_eq!(a.inputs[0].sha256, hex(&crate::run::checkpoint::sha256::sha256(b"some values")));
    a.may_resume(&a, "a.ckpt").unwrap();
    std::fs::write(&values, b"some valuez").unwrap();
    let b = Identity::of(&r).unwrap();
    for e in [b.may_resume(&a, "a.ckpt").unwrap_err(), b.may_branch(&a).unwrap_err()] {
        assert!(e.contains("the file of [initial_data] file holds something else") && e.contains("values.bin"), "{e}");
    }
    assert!(r.identity.may_branch(&a).unwrap_err().contains("is not read by this run file"));
    assert!(a.may_branch(&r.identity).unwrap_err().contains("was not read by the checkpoint's run"));
    let _ = std::fs::remove_dir_all(&dir);
}
