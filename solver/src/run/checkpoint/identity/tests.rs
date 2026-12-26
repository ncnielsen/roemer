//! Tests of the version-2 identity.
use super::*;

const STAR: &str = "format = 2\n[grid]\nspacing = 1.0\npoints = 25\nlevels = 2\nfollow = 1\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\n[evolution]\nt_end = 1.5\n[[observe]]\nkind = \"fluid\"\nevery = 0.25\n[[observe]]\nkind = \"tracers\"\nevery = 0.5\ncount = 4\n";

fn rf(text: &str) -> RunFile {
    crate::run::runfile::parse_with(text, &crate::run::registry::for_tests()).unwrap()
}

fn id(text: &str) -> Identity {
    Identity::without_inputs(&rf(text))
}

/// The text of a refined star, part by part, exactly (the canonical form is a format: a change here invalidates
/// every version-2 checkpoint, so it must be deliberate).
#[test]
fn the_canonical_text_of_a_star() {
    let i = id(STAR);
    assert_eq!(
        i.state,
        "[grid]\nspacing = 1.0\npoints = 25\nlevels = 2\ncentre = [0.0, 0.0, 0.0]\nperiodic = false\nfollow = { puncture = 1 }\nfollow_from = 1\nchains_from = \"none\"\nchain_points = 25\ncommon_points = 25\nadaptive = false\n[initial_data]\nkind = \"tov\"\nk = 100.0\ngamma = 2.0\nrho_c = 0.00128\nrho_atm = 1e-10\npressure_factor = 1.0\nvelocity = 0.0\n[initial_data.eos]\nkind = \"polytrope\"\n[formulation]\nscheme = \"z4c\"\ninitial_lapse = \"one\"\ncowling = false\n[physics]\nfluid = true\nfluid_ghost_cells = 2\n"
    );
    assert_eq!(
        i.numerics,
        "[evolution]\nt_end = 1.5\ncourant = 0.25\ndissipation = 0.1\n[gauge]\nkappa1 = 0.02\nkappa2 = 0.0\neta = 2.0\nevolve_lapse = true\nharmonic = false\nevolve_shift = true\nharmonic_shift = false\ndriver_unit = false\n[fluid]\nreconstruction = \"mc\"\nriemann = \"hlle\"\npositivity = false\nexcision_lapse = \"default\"\nprolongation = \"mc\"\n[fluid.atmosphere]\nthreshold = 100.0\nreset_below = \"default\"\ncold_below = \"default\"\nprofile = \"none\"\npressure_floor = \"default\"\nfailed_recovery = \"keep_density\"\n"
    );
    // (the file gives no failed_recovery: the default since 0.10, keep_density, Breaking; its identity names the
    // treatment, so a checkpoint of the earlier default is told apart, run::resume::as_started; nor prolongation:
    // the default since 0.10 on refined grids, mc, Breaking, named in the identity of a refined fluid run only)
    assert_eq!(i.observers, ["kind = \"fluid\", every = 0.25", "kind = \"tracers\", every = 0.5, \"count\" = 4"]);
}

/// The device is not part of the identity; numerics change only the numerics, observers only the observers, and
/// the state's keys only the state.
#[test]
fn each_key_lands_in_its_part() {
    let base = id(STAR);
    assert_eq!(id(&STAR.replace("t_end = 1.5", "t_end = 1.5\ndevice = \"gpu\"")), base, "the device");
    for numerics in ["t_end = 3.0", "t_end = 1.5\ncourant = 0.2", "t_end = 1.5\ndissipation = 0.3", "t_end = 1.5\ndissipation_shift_weight = \"8/3\"", "t_end = 1.5\nimpose_algebraic_constraints = true", "t_end = 1.5\nricci_gamma = \"from-metric\"", "t_end = 1.5\ndissipation_weight = \"sqrt-chi\"", "t_end = 1.5\nouter_edge = \"sommerfeld\"", "t_end = 1.5\nricci_gamma = \"from-metric\"\ndissipation_weight = \"sqrt-chi\"", "t_end = 1.5\n[fluid]\nriemann = \"hllc\"", "t_end = 1.5\n[fluid]\nexcision_lapse = 0.3", "t_end = 1.5\n[fluid]\nface_metric = \"four_point\"", "t_end = 1.5\n[fluid]\nface_metric = \"from_points\"", "t_end = 1.5\n[fluid.atmosphere]\nthreshold = 10.0"] {
        let i = id(&STAR.replace("t_end = 1.5", numerics));
        assert_eq!(i.state, base.state, "{numerics}");
        assert_ne!(i.numerics, base.numerics, "{numerics}");
        assert_eq!(i.observers, base.observers, "{numerics}");
        i.may_branch(&base).unwrap();
        assert!(i.may_resume(&base).unwrap_err().contains("the numerics differ"), "{numerics}");
    }
    // the defaults written out are the file without them, and the two keys together are neither of them alone
    let with = |keys: &str| id(&STAR.replace("t_end = 1.5", &format!("t_end = 1.5\n{keys}")));
    let (ricci, weight) = ("ricci_gamma = \"from-metric\"\n", "dissipation_weight = \"sqrt-chi\"\n");
    assert_eq!(with("ricci_gamma = \"evolved\"\ndissipation_weight = \"one\"\nouter_edge = \"interior-rate\""), base);
    assert_eq!(with("[fluid]\nface_metric = \"mean\""), base);
    let both = with(&format!("{ricci}{weight}"));
    for one in [with(ricci), with(weight)] {
        assert!(both.may_resume(&one).unwrap_err().contains("the numerics differ"));
    }
    let g = id(&STAR.replace("[initial_data]", "[gauge]\neta = 1.0\n[initial_data]"));
    assert!(g.state == base.state && g.numerics != base.numerics);
    for state in ["points = 29", "points = 25\ncentre = [1.0, 0.0, 0.0]"] {
        let i = id(&STAR.replace("points = 25", state));
        assert_ne!(i.state, base.state, "{state}");
        let e = i.may_branch(&base).unwrap_err();
        assert!(e.contains("cannot branch") && e.contains("[grid]"), "{e}");
    }
    let rho = id(&STAR.replace("rho_c = 1.28e-3", "rho_c = 1.3e-3"));
    assert!(rho.may_branch(&base).unwrap_err().contains("[initial_data] rho_c"));
    assert!(id(&STAR.replace("t_end = 1.5", "t_end = 1.5\ncowling = true")).may_branch(&base).unwrap_err().contains("cowling"));
    // the ghost cells: MC (2) and the higher-order reconstructions (4) cannot be exchanged, the latter among themselves can
    let w = id(&STAR.replace("t_end = 1.5", "t_end = 1.5\n[fluid]\nreconstruction = \"wenoz\""));
    assert!(w.may_branch(&base).unwrap_err().contains("fluid_ghost_cells"));
    id(&STAR.replace("t_end = 1.5", "t_end = 1.5\n[fluid]\nreconstruction = \"ppm\"")).may_branch(&w).unwrap();
    let o = id(&STAR.replace("count = 4", "count = 5"));
    assert!(o.state == base.state && o.numerics == base.numerics && o.observers[1] != base.observers[1]);
    assert!(o.may_resume(&base).unwrap_err().contains("observers"));
    o.may_branch(&base).unwrap();
    base.may_resume(&base).unwrap();
}

/// Equal run files give equal text whatever their layout in the file (key order, comments, number spelling).
#[test]
fn the_text_is_canonical() {
    let a = "format = 2\n[grid]\nspacing = 0.5\npoints = 41\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\n[evolution]\nt_end = 1.0\n[[observe]]\nkind = \"constraints\"\nevery = 0.5\nr_out = 6.0\nr_in = 1.0\n";
    let b = "format = 2\n# a comment\n[evolution]\nt_end = 1\n[initial_data]\nrho_c = 0.00128\nkind = \"tov\"\n[grid]\npoints = 41\nspacing = 5e-1\n[[observe]]\nr_in = 1.0\nr_out = 6.0\nkind = \"constraints\"\nevery = 0.5\n";
    assert_eq!(id(a), id(b));
}

/// Every kind of initial data and option prints (and differs where the run files differ): punctures with the
/// spectral solver, XCTS black holes and a star with a table, stars with a piecewise polytrope, adaptive
/// refinement, chains, an extension's kind.
#[test]
fn every_kind_prints() {
    let texts = [
        "format = 2\n[grid]\nspacing = 0.4\npoints = 25\nlevels = 2\n[initial_data]\nkind = \"punctures\"\nsolver = \"spectral\"\nn_a = 12\nn_b = 12\nn_phi = 4\n[[initial_data.puncture]]\nmass = 0.5\nposition = [1.05, 0.05, 0.05]\nmomentum = [0.0, 0.1, 0.0]\n[[initial_data.puncture]]\nmass = 0.5\nposition = [-0.95, 0.05, 0.05]\n[evolution]\nt_end = 1.0\n",
        "format = 2\n[grid]\nspacing = 0.4\npoints = 25\nlevels = 3\n[initial_data]\nkind = \"xcts\"\nomega = [0.0, 0.0, 0.02]\n[[initial_data.black_hole]]\nmass = 0.5\nposition = [1.05, 0.05, 0.05]\n[evolution]\nt_end = 1.0\n",
        "format = 2\n[grid]\nspacing = 0.5\npoints = 41\n[initial_data]\nkind = \"xcts\"\n[initial_data.star]\nrho_c = 1.28e-3\n[fluid]\neos = \"sly\"\n[evolution]\nt_end = 1.0\n",
        "format = 2\n[grid]\nspacing = 1.0\npoints = 41\nlevels = 2\nchains_from = 1\nchain_points = 21\n[initial_data]\nkind = \"stars\"\n[[initial_data.star]]\nrho_c = 1.28e-3\nposition = [-10.0, 0.0, 0.0]\n[[initial_data.star]]\nrho_c = 1.28e-3\nposition = [10.0, 0.0, 0.0]\nvelocity = [0.0, -0.05, 0.0]\n[fluid.eos]\nkind = \"piecewise\"\nk0 = 8.95e-2\ngammas = [1.357, 3.0]\ndensities = [2.0e-4]\n[evolution]\nt_end = 1.0\n",
        "format = 2\n[grid]\nspacing = 0.8\npoints = 29\nlevels = 3\nadaptive = true\nregrid_every = 2\ncriterion = \"lapse_gradient\"\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nmass = 0.5\nposition = [-2.95, 0.05, 0.05]\n[[initial_data.puncture]]\nmass = 0.5\nposition = [2.95, 0.05, 0.05]\n[evolution]\nt_end = 1.6\n",
        "format = 2\n[grid]\nspacing = 0.5\npoints = 25\n[initial_data]\nkind = \"my_extension\"\namplitude = 1e-3\nlist = [1, 2.5, \"x\"]\n[initial_data.nested]\na = 1\n[evolution]\nt_end = 1.0\n",
    ];
    let ids: Vec<Identity> = texts.iter().map(|t| id(t)).collect();
    for (i, a) in ids.iter().enumerate() {
        for b in &ids[i + 1..] {
            assert_ne!(a.state, b.state);
        }
        // no Debug forms in the text
        assert!(!a.state.contains("Spec") && !a.state.contains("Some(") && !a.state.contains("Float("), "{}", a.state);
    }
    assert!(ids[0].state.contains("solver = \"spectral\"\nn_a = 12") && ids[0].state.contains("[initial_data.puncture.2]"));
    assert!(ids[2].state.contains("[initial_data.star.eos]\nkind = \"builtin\"\nname = \"sly\"\ngamma_th = 1.75"));
    assert!(ids[3].state.contains("[initial_data.star.2]") && ids[3].state.contains("kind = \"piecewise\"\nk0 = 0.0895"));
    assert!(ids[4].state.contains("criterion = \"lapse_gradient\""));
    assert!(ids[5].state.contains("\"amplitude\" = 0.001") && ids[5].state.contains("\"nested\" = { \"a\" = 1 }"));
    // vacuum: no fluid numerics
    assert!(!ids[0].numerics.contains("[fluid]") && ids[2].numerics.contains("[fluid]"));
}

/// The header tables round-trip (also the inputs, with LORENE's Γ and K computationally equivalent, identical to the
/// last bit).
#[test]
fn header_round_trip() {
    let mut i = id(STAR);
    i.inputs.push(Input { path: "data/bns.lorene".into(), bytes: 12345, sha256: "ab".repeat(32), lorene_gamma_k: Some((2.0, 123.64890000000001)) });
    i.inputs.push(Input { path: "eos/table.h5".into(), bytes: 7, sha256: "cd".repeat(32), lorene_gamma_k: None });
    let (a, b) = i.to_header();
    // through TOML text, as in a checkpoint's header
    let mut h = toml::Table::new();
    h.insert("identity".into(), toml::Value::Table(a));
    h.insert("inputs".into(), toml::Value::Table(b));
    let text = toml::to_string(&h).unwrap();
    let back: toml::Table = text.parse().unwrap();
    let j = Identity::from_header(back["identity"].as_table().unwrap(), back.get("inputs").and_then(|v| v.as_table())).unwrap();
    assert_eq!(i, j);
    assert_eq!(j.inputs[0].lorene_gamma_k.unwrap().1.to_bits(), 123.64890000000001f64.to_bits());
    let mut old = back["identity"].as_table().unwrap().clone();
    old.insert("version".into(), toml::Value::Integer(1));
    assert!(Identity::from_header(&old, None).unwrap_err().contains("version 1"));
}

/// A LORENE run's identity holds the values file's size, SHA-256 and the data set's Γ and K; a changed file refuses
/// resume and branch, naming it (finding 1.14).
#[test]
fn a_changed_input_file_is_named() {
    let dir = std::env::temp_dir().join(format!("nr_identity_inputs_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let tov = crate::hydro::fluid3d::Tov::solve(100.0, 2.0, 1.28e-3);
    let (n, h) = (9usize, 2.0);
    let c = (n - 1) as f64 / 2.0;
    let pts: Vec<[f64; 3]> = (0..n * n * n).map(|p| [(p / (n * n)) as f64, ((p / n) % n) as f64, (p % n) as f64].map(|i| (i - c) * h)).collect();
    let pp = dir.join("points.bin");
    crate::initial_data::lorene::write_points(&pp, &pts).unwrap();
    let values = dir.join("values.bin");
    let raw = crate::initial_data::lorene::RawValues::synthetic_tov(&pp, &tov).unwrap();
    raw.write(&values).unwrap();
    let text = format!("format = 2\n[grid]\nspacing = 2.0\npoints = 9\n[initial_data]\nkind = \"lorene\"\nfile = {:?}\n[evolution]\nt_end = 1.0\n", values.display().to_string());
    let r = rf(&text);
    let a = Identity::of(&r).unwrap();
    assert_eq!(a.inputs.len(), 1);
    let inp = &a.inputs[0];
    assert_eq!(inp.bytes, std::fs::metadata(&values).unwrap().len());
    assert_eq!(inp.sha256, hex(&crate::run::checkpoint::sha256::sha256(&std::fs::read(&values).unwrap())));
    let (g, k) = inp.lorene_gamma_k.unwrap();
    assert!(g == 2.0 && (k - 100.0).abs() < 1e-9, "Γ {g}, K {k}");
    a.may_resume(&a).unwrap();
    // the same file rewritten with one byte changed
    let mut bytes = std::fs::read(&values).unwrap();
    let last = bytes.len() - 1;
    bytes[last] ^= 1;
    std::fs::write(&values, &bytes).unwrap();
    let b = Identity::of(&r).unwrap();
    let e = b.may_resume(&a).unwrap_err();
    assert!(e.contains(&format!("input {} changed since the checkpoint", values.display())), "{e}");
    assert!(b.may_branch(&a).unwrap_err().contains("changed since the checkpoint"));
    assert!(Identity::without_inputs(&r).may_resume(&a).unwrap_err().contains("is not read by this run file"));
    let _ = std::fs::remove_dir_all(&dir);
}

/// A checkpoint of a periodic box without cosmology from when the box went from `[grid] centre` on is refused, with the
/// reason, for a resume and for a branch, in both versions; a cosmological run's identity still says `periodic = true`.
#[test]
fn a_periodic_box_of_before_is_refused() {
    let r = rf("format = 3\n[grid]\nspacing = 0.5\npoints = 25\nboundary = \"periodic\"\n[initial_data]\nkind = \"flat\"\n[evolution]\nt_end = 1.0\n");
    let now = Identity::without_inputs(&r);
    let before = Identity { state: now.state.replace("periodic = \"about centre\"", "periodic = true"), ..now.clone() };
    assert_ne!(now, before);
    now.may_resume(&now).unwrap();
    now.may_branch(&now).unwrap();
    for e in [now.may_resume(&before).unwrap_err(), now.may_branch(&before).unwrap_err()] {
        assert!(e.contains("now lies about [grid] centre"), "{e}");
    }
    let v1 = &crate::run::checkpoint::identity_v1::forms(&r)[0];
    assert!(crate::run::checkpoint::identity_v1::box_moved(v1, &r));
    assert!(crate::run::checkpoint::identity_v1::check_branch(v1, &r).map(|_| ()).unwrap_err().contains("now lies about [grid] centre"));
    let universe = rf("format = 3\n[grid]\npoints = 32\nspacing = 0.2\nboundary = \"periodic\"\n[initial_data]\nkind = \"flrw\"\nh0 = 1.0\n[evolution]\nt_end = 6.0\n");
    assert!(Identity::without_inputs(&universe).state.contains("\nperiodic = true\n"));
    assert!(!crate::run::checkpoint::identity_v1::box_moved(&crate::run::checkpoint::identity_v1::forms(&universe)[0], &universe));
}
