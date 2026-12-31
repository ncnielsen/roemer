use super::*;
use crate::run::runfile::{parse, parse_with};

const FLAT: &str = r#"
format = 4
defaults = "0.16"
system = "vacuum"
[grid]
spacing = 0.5
points = 17
[initial_data]
kind = "flat"
[gauge]
eta = 2.0
[evolution]
t_end = 1.0
[evolution.damping]
kappa1 = 0.02
"#;

/// The pieces of the program, in their order: those of the main reader, then the entries with build functions (the fundamental fields,
/// FUKA's data, the neutrinos, cosmology and the worldtube observer).
#[test]
fn the_builtin_pieces() {
    let r = Registry::builtin();
    assert_eq!(r.observer_kinds(), ["constraints", "adm", "horizon", "track", "psi4", "waves", "fluid", "fields", "tracers", "magnetic", "noether", "neutrinos", "flrw", "gw_spectrum", "cce_worldtube"]);
    for kind in ["boson_star", "proca_star"] {
        let e = r.initial_data_entry(kind).unwrap();
        assert!(e.build.is_some(), "{kind}");
    }
    assert_eq!(r.observer_entry("noether").unwrap().requires, ["boson_star", "proca_star"]);
    assert_eq!(r.initial_data_kinds(), ["flat", "punctures", "tov", "stars", "xcts", "lorene", "boson_star", "proca_star", "fuka_hole", "fuka", "curvature_perturbation", "curvature_bump", "flrw"]);
    assert_eq!(r.section_tables(), ["grid", "initial_data", "boundary", "gauge", "evolution", "device", "checkpoint", "fluid", "complex_scalar", "observe", "neutrinos"]);
    for kind in crate::spacetime::cosmology::run::KINDS {
        assert_eq!(r.initial_data_entry(kind).unwrap().systems, [SystemKind::Cosmology], "{kind}");
    }
    let n = r.section_entry("neutrinos").unwrap();
    assert!(n.build.is_some() && n.systems == [SystemKind::FluidTree]);
    assert_eq!(r.observer_entry("neutrinos").unwrap().requires, ["[neutrinos]"]);
}

#[test]
fn suggestions_for_misspelt_names() {
    let r = Registry::builtin();
    assert_eq!(suggestion("puncture", r.initial_data_kinds().into_iter()), "; did you mean 'punctures'?");
    assert_eq!(suggestion("constraint", r.observer_kinds().into_iter()), "; did you mean 'constraints'?");
    assert_eq!(suggestion("evolutoin", r.section_tables().into_iter()), "; did you mean 'evolution'?");
    // nothing near: no suggestion
    assert_eq!(suggestion("light_ring", r.initial_data_kinds().into_iter()), "");
    assert_eq!(suggestion("foo", r.initial_data_kinds().into_iter()), "");
    assert_eq!(distance("kitten", "sitting"), 3);
    // review 5.5: `kind = "puncture"` names the kind meant
    let e = parse(&FLAT.replace("\"flat\"", "\"puncture\"")).unwrap_err();
    assert!(e.contains("did you mean 'punctures'?") && e.contains("kinds: flat, punctures"), "{e}");
    let e = parse(&FLAT.replace("[evolution]", "[evolutoin]")).unwrap_err();
    assert!(e.contains("unknown section or key 'evolutoin'; did you mean 'evolution'?"), "{e}");
    let e = parse(&format!("{FLAT}[[observe]]\nkind = \"constraint\"\nevery = 1.0\n")).unwrap_err();
    assert!(e.contains("[[observe 1]] kind: 'constraint'; did you mean 'constraints'? (one of constraints, adm"), "{e}");
    let e = parse(&format!("{FLAT}[[observe]]\nkind = \"adm\"\nevery = 1.0\nradiu = 3.0\n")).unwrap_err();
    assert!(e.contains("unknown key 'radiu'; did you mean 'radius'?"), "{e}");
}

/// A toy extension's pieces, registered by hand.
struct Dust;
impl InitialData for Dust {
    fn describe(&self) -> String {
        "flat space, by an extension".into()
    }
    fn at(&self, _x: [f64; 3], _p: &mut PointState) -> crate::Result<()> {
        Ok(())
    }
    fn positions(&self) -> Vec<[f64; 3]> {
        vec![[0.0; 3]]
    }
}
fn dust(t: &toml::Table) -> crate::Result<Box<dyn InitialData>> {
    match t.get("amount").and_then(|v| v.as_float()) {
        Some(a) if a < 0.0 => Err(format!("amount = {a}: use a non-negative amount").into()),
        _ => Ok(Box::new(Dust)),
    }
}
const DUST_KEYS: &[KeySpec] = &[KeySpec::new("amount", KeyType::Number).doc("how much")];
const DUST: InitialDataEntry = InitialDataEntry { kind: "dust", keys: DUST_KEYS, systems: &[SystemKind::VacuumTree], start: Start::Chosen, doc: "toy", build: Some(dust) };

fn with_dust(owner: &'static str) -> Registry {
    let mut r = Registry::builtin().clone();
    r.as_owner(owner, |r| r.initial_data(DUST)).unwrap();
    r
}

/// A piece has its extension's name before its own, so that only an extension can take its own names twice.
#[test]
fn a_name_taken_twice_is_an_error() {
    let mut r = with_dust("ext_a");
    let e = r.as_owner("ext_a", |r| r.initial_data(DUST)).unwrap_err();
    assert_eq!(e, "initial data kind 'ext_a:dust' is registered twice: by ext_a and by ext_a");
    let e = r.as_owner(BUILTIN, |r| r.initial_data(InitialDataEntry { kind: "punctures", ..DUST })).unwrap_err();
    assert_eq!(e, "initial data kind 'punctures' is registered twice: by roemer and by roemer");
    fn none(_: &toml::Table) -> crate::Result<Box<dyn Physics>> {
        Err("not built".into())
    }
    let light = |table: &'static str| SectionEntry { table, keys: &[], systems: &[SystemKind::VacuumTree], doc: "", build: Some(none), matter: None };
    let watch = ObserverEntry { kind: "adm", keys: &[], systems: &[SystemKind::VacuumTree], requires: &[], doc: "", build: Some(|_| Err("not built".into())) };
    r.as_owner("ext_b", |r| {
        r.initial_data(DUST)?;
        r.initial_data(InitialDataEntry { kind: "punctures", ..DUST })?;
        r.observer(watch)?;
        r.section(light("ext_b"))?;
        r.section(light("gauge"))
    })
    .unwrap();
    assert_eq!(r.initial_data_kinds().last_chunk(), Some(&["ext_a:dust", "ext_b:dust", "ext_b:punctures"]));
    assert_eq!(r.observer_kinds().last(), Some(&"ext_b:adm"));
    assert_eq!(r.section_tables().last_chunk(), Some(&["extension.ext_b", "extension.ext_b.gauge"]));
    let e = r.as_owner("ext_b", |r| r.section(light("gauge"))).unwrap_err();
    assert!(e.contains("run-file table 'extension.ext_b.gauge' is registered twice: by ext_b and by ext_b"), "{e}");
    // an extension's entry has a builder; names are plain keys
    let e = r.as_owner("ext_b", |r| r.initial_data(InitialDataEntry { kind: "ash", build: None, ..DUST })).unwrap_err();
    assert!(e.contains("needs a build function"), "{e}");
    let e = r.as_owner("ext_b", |r| r.initial_data(InitialDataEntry { kind: "Ash Cloud", ..DUST })).unwrap_err();
    assert!(e.contains("lower-case"), "{e}");
    assert_eq!(r.pieces_of("ext_a"), ["initial data kind \"ext_a:dust\": toy (keys: amount)"]);
}

#[test]
fn an_extension_kind_parses_with_its_registry_only() {
    let text = FLAT.replace("kind = \"flat\"", "kind = \"ext_a:dust\"\namount = 2.0");
    // without the extension: not a kind
    let e = parse(&text).unwrap_err();
    assert!(e.contains("[initial_data] kind = \"ext_a:dust\": this file needs the extension `ext_a`, which this program does not have"), "{e}");
    let r = with_dust("ext_a");
    let rf = parse_with(&text, &r).unwrap();
    assert!(matches!(&rf.initial_data, InitialDataSpec::Other { kind, table } if kind == "ext_a:dust" && table.get("amount").and_then(|v| v.as_float()) == Some(2.0)));
    // its keys and its own checks, when the file is read
    let e = parse_with(&text.replace("amount", "amont"), &r).unwrap_err();
    assert!(e.contains("[initial_data] ext_a:dust: unknown key 'amont'; did you mean 'amount'?"), "{e}");
    let e = parse_with(&text.replace("amount = 2.0", "amount = \"lots\""), &r).unwrap_err();
    assert!(e.contains("amount must be a number"), "{e}");
    let e = parse_with(&text.replace("2.0", "-1.0"), &r).unwrap_err();
    assert_eq!(e, "[initial_data] ext_a:dust: amount = -1: use a non-negative amount");
    // data are made on the processor, whatever evolves them
    assert!(parse_with(&text.replace("[evolution]\n", "[device]\nkind = \"gpu\"\n[evolution]\n"), &r).unwrap().device.is_gpu());
    // the description and the boxes (chains around its objects)
    assert!(r.describe(&rf).contains("; initial data: flat space, by an extension"), "{}", r.describe(&rf));
    let chains = parse_with(&text.replace("points = 17", "points = 17\nlevels = 2\n[grid.chains]\nfirst_level = 2\npoints = 17"), &r).unwrap();
    let tree = r.build(&chains).unwrap();
    assert_eq!(tree.levels[1].len(), 1);
}

/// A file without pieces of extensions parses to the same values with or without them.
#[test]
fn files_without_extension_pieces_parse_the_same() {
    let r = with_dust("ext_a");
    for text in [FLAT.to_string(), format!("{FLAT}[[observe]]\nkind = \"adm\"\nevery = 1.0\nradius = 2.0\n")] {
        let a = parse(&text).unwrap();
        let b = parse_with(&text, &r).unwrap();
        assert_eq!(a, b);
    }
}

#[test]
fn two_extensions_claiming_a_file_is_an_error() {
    struct A(&'static str);
    impl crate::run::extension::Extension for A {
        fn name(&self) -> &'static str {
            self.0
        }
        fn about(&self) -> &'static str {
            ""
        }
        fn claims(&self, text: &str) -> bool {
            text.contains("format = 1")
        }
    }
    let (a, b) = (A("one"), A("two"));
    let exts: [&dyn crate::run::extension::Extension; 2] = [&a, &b];
    assert!(crate::run::extension::claimant(&exts, "format = 9").unwrap().is_none());
    assert_eq!(crate::run::extension::claimant(&exts[..1], "format = 1").unwrap().map(|e| e.name()), Some("one"));
    let e = crate::run::extension::claimant(&exts, "format = 1").err().unwrap();
    assert!(e.contains("two extensions read this file: one and two"), "{e}");
    // an extension's default check: it reads no files of its own
    assert!(crate::run::extension::Extension::check(&a, "x", "").unwrap_err().contains("reads no run files of its own"));
}

/// The fundamental fields through the registry: `noether` needs their initial data, `describe` names the field on the
/// boxes, and a boson-star run with `[grid.chains]` (one chain per star) stopped and resumed is
/// computationally equivalent (identical to the last bit) to the straight run.
#[test]
fn boson_stars_through_the_registry() {
    let e = parse(&FLAT.replace("t_end = 1.0", "t_end = 1.0\n[[observe]]\nkind = \"noether\"\nevery = 0.5")).unwrap_err();
    assert!(e.contains("noether"), "{e}");
    let star = |keys: &str| FLAT.replace("\"vacuum\"", "\"complex_scalar\"").replace("kind = \"flat\"", &format!("kind = \"boson_star\"\n[[initial_data.star]]\ncentral_amplitude = 0.07\nposition = [0.0, 0.0, 0.0]\n[complex_scalar]\n{keys}"));
    let e = parse(&star("potentail = \"mini\"")).unwrap_err();
    assert!(e.contains("did you mean 'potential'?"), "{e}");
    let e = parse(&star("potential = \"solitonic\"\nsigma0 = -1.0")).unwrap_err();
    assert!(e.contains("[complex_scalar] sigma0 = -1.0: use a number > 0"), "{e}");
    let text = r#"
format = 4
defaults = "0.16"
system = "complex_scalar"
[grid]
spacing = 1.2
points = 25
levels = 3
[grid.chains]
first_level = 3
points = 13
[complex_scalar]
potential = "mini"
[initial_data]
kind = "boson_star"
dr = 0.002
superposition = "plain"
[[initial_data.star]]
central_amplitude = 0.05
position = [-3.0, 0.0, 0.0]
[[initial_data.star]]
central_amplitude = 0.05
position = [3.0, 0.0, 0.0]
[gauge]
eta = 2.0
[evolution]
t_end = 1.2
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "noether"
every = 0.3
[[observe]]
kind = "constraints"
every = 0.3
"#;
    let rf = parse(text).unwrap();
    let d = crate::run::runner::describe(&rf);
    assert!(d.contains("2 boson star(s), mini potential, plain superposition") && d.contains("(10 fields)"), "{d}");
    let r = crate::run::runner::build(&rf).unwrap();
    assert_eq!(r.levels[2].len(), 2, "one chain per star");
    let base = std::env::temp_dir().join(format!("nr_registry_bs_{}", std::process::id()));
    let (a, b) = (base.join("straight"), base.join("resumed"));
    let opts = crate::run::runner::RunOptions::default();
    crate::run::runner::run_with(&rf, "bs", &a, &[], &opts, |_| {}).unwrap();
    crate::run::runner::run_with(&rf, "bs", &b, &[], &opts.clone().stop_after_steps(Some(3)), |_| {}).unwrap();
    crate::run::runner::run_with(&rf, "bs", &b, &[], &opts, |_| {}).unwrap();
    let read = |d: &std::path::Path| crate::run::output::RunOutput::read(&d.join("bs.h5")).unwrap();
    let (x, y) = (read(&a), read(&b));
    let bits = |rows: &Vec<Vec<f64>>| rows.iter().flatten().map(|v| v.to_bits()).collect::<Vec<_>>();
    for s in ["noether", "constraints"] {
        let (p, q) = (x.series(s).unwrap(), y.series(s).unwrap());
        assert_eq!(p.columns, q.columns);
        assert_eq!(p.rows.len(), 5, "{s}");
        assert_eq!(bits(&p.rows), bits(&q.rows), "{s}: resumed run differs");
    }
    assert_eq!(x.series("noether").unwrap().columns, ["t", "N", "max_abs_phi"]);
    let _ = std::fs::remove_dir_all(&base);
}

/// An extension's error of a kind arrives with it, at the reader's and at the runner's caller; one made from a text
/// gets the kind of the place that called the function. The messages are the same.
#[test]
fn an_extensions_errors_keep_their_kind() {
    use crate::Error;
    /// Fails at `at` (a build function "build", "prepare", "at", "observe", "every_step", "restore"), with a kind or without.
    #[derive(Clone)]
    struct Fails {
        at: String,
        named: bool,
    }
    impl Fails {
        fn of(t: &toml::Table) -> Self {
            Fails { at: t["at"].as_str().unwrap().into(), named: t["named"].as_bool().unwrap() }
        }
        fn here(&self, at: &str) -> crate::Result<()> {
            match (self.at == at, self.named) {
                (false, _) => Ok(()),
                (true, true) => Err(Error::eos("broken")),
                (true, false) => Err("broken".into()),
            }
        }
    }
    impl InitialData for Fails {
        fn describe(&self) -> String {
            "fails".into()
        }
        fn prepare(&mut self, _run: &RunInfo) -> crate::Result<()> {
            self.here("prepare")
        }
        fn at(&self, _x: [f64; 3], _p: &mut PointState) -> crate::Result<()> {
            self.here("at")
        }
    }
    impl crate::run::StepObserver for Fails {
        fn has_every_step(&self) -> bool {
            true
        }
        fn every_step(&mut self, _cx: &mut crate::run::ObserveCx) -> crate::Result<()> {
            self.here("every_step")
        }
        fn observe(&mut self, _cx: &mut crate::run::ObserveCx) -> crate::Result<Option<Vec<f64>>> {
            self.here("observe").map(|_| None)
        }
        fn restore(&mut self, _v: &[f64], _mode: crate::run::Restore) -> crate::Result<()> {
            self.here("restore")
        }
    }
    const KEYS: &[KeySpec] = &[KeySpec::new("at", KeyType::Text), KeySpec::new("named", KeyType::Bool)];
    fn data(t: &toml::Table) -> crate::Result<Box<dyn InitialData>> {
        let f = Fails::of(t);
        f.here("build")?;
        Ok(Box::new(f))
    }
    fn watch(a: &ObserverArgs) -> crate::Result<BuiltObserver> {
        let f = Fails::of(&a.spec.keys.clone().into_iter().collect());
        f.here("build observer")?;
        Ok(BuiltObserver { columns: vec!["t".into()], observer: Box::new(f) })
    }
    let mut r = Registry::builtin().clone();
    r.as_owner("ext", |r| {
        r.initial_data(InitialDataEntry { kind: "fails", keys: KEYS, systems: &[SystemKind::VacuumTree], start: Start::Chosen, doc: "", build: Some(data) })?;
        r.observer(ObserverEntry { kind: "watch", keys: KEYS, systems: &[SystemKind::VacuumTree], requires: &[], doc: "", build: Some(watch) })
    })
    .unwrap();
    let reg = std::sync::Arc::new(r);
    let dir = std::env::temp_dir().join(format!("nr_registry_kinds_{}", std::process::id()));
    let run = |at: &str, named: bool, stop: Option<usize>| -> crate::Result<()> {
        let keys = format!("at = \"{at}\"\nnamed = {named}\n");
        let text = format!("{}[[observe]]\nkind = \"ext:watch\"\nevery = 0.25\n{keys}", FLAT.replace("kind = \"flat\"\n", &format!("kind = \"ext:fails\"\n{keys}")));
        let rf = parse_with(&text, &reg)?;
        crate::run::runner::run_with(&rf, "k", &dir, &[], &crate::run::runner::RunOptions::default().registry(reg.clone()).stop_after_steps(stop), |_| {})
    };
    for (at, text, place) in [
        ("build", "[initial_data] ext:fails: broken", Error::run_file as fn(String) -> Error),
        ("prepare", "[initial_data] ext:fails: broken", Error::initial_data),
        ("at", "]: broken", Error::initial_data),
        ("build observer", "[[observe 1]] ext:watch: broken", Error::run_file),
        ("every_step", "broken", Error::numerics),
        ("observe", "broken", Error::numerics),
        ("restore", "broken", Error::checkpoint),
    ] {
        for named in [true, false] {
            let _ = std::fs::remove_dir_all(&dir);
            if at == "restore" {
                // (the checkpoint's identity holds the keys, so both runs have these)
                run(at, named, Some(1)).unwrap();
            }
            let e = run(at, named, None).unwrap_err();
            let kind = if named { Error::eos } else { place };
            assert!(e.message().ends_with(text), "{at}: {e}");
            assert_eq!(e, kind(e.message().to_string()), "{at}, named: {named}");
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// An observer's columns that a file cannot give back stop the run before its first step.
#[test]
fn columns_that_a_file_cannot_hold_stop_the_run_before_its_first_step() {
    struct Never;
    impl crate::run::StepObserver for Never {
        fn observe(&mut self, _cx: &mut crate::run::ObserveCx) -> crate::Result<Option<Vec<f64>>> {
            panic!("a step was taken")
        }
    }
    fn watch(a: &ObserverArgs) -> crate::Result<BuiltObserver> {
        let names = a.spec.keys["columns"].as_array().unwrap().iter().map(|c| c.as_str().unwrap().to_string()).collect();
        Ok(BuiltObserver { columns: names, observer: Box::new(Never) })
    }
    const KEYS: &[KeySpec] = &[KeySpec::new("columns", KeyType::Texts)];
    let mut r = Registry::builtin().clone();
    r.as_owner("ext", |r| r.observer(ObserverEntry { kind: "watch", keys: KEYS, systems: &[SystemKind::VacuumTree], requires: &[], doc: "", build: Some(watch) })).unwrap();
    let reg = std::sync::Arc::new(r);
    let dir = std::env::temp_dir().join(format!("nr_registry_columns_{}", std::process::id()));
    for (columns, says) in [("[\"t\", \"x,y\"]", "series 'ext:watch': the column 'x,y'"), ("[\"t\", \"x/y\"]", "'x/y'"), ("[\"t\", \"x\", \"x\"]", "two columns are named 'x'")] {
        let rf = parse_with(&format!("{FLAT}[[observe]]\nkind = \"ext:watch\"\nevery = 1.0\ncolumns = {columns}\n"), &reg).unwrap();
        let e = crate::run::runner::run_with(&rf, "c", &dir, &[], &crate::run::runner::RunOptions::default().registry(reg.clone()), |_| {}).unwrap_err();
        assert!(matches!(&e, crate::Error::Output { message } if message.contains(says)), "{e}");
        assert!(!dir.join("c.h5").exists());
    }
    let _ = std::fs::remove_dir_all(&dir);
}

/// The guide's page of keys is the one the table of keys gives.
#[test]
fn the_guide_lists_the_keys_of_the_table() {
    let file = concat!(env!("CARGO_MANIFEST_DIR"), "/../docs/guide/src/run-file-keys.md");
    let page = std::fs::read_to_string(file).unwrap();
    assert!(page == keys_page(), "run-file-keys.md is not what the table of keys gives: cargo run --release --example run_file_keys > docs/guide/src/run-file-keys.md");
}

/// What a row says of itself is true: its default is a value it may have, a condition names keys there are, words are known where
/// they are used ([`keys::Keys::choice`]), and no table names a key twice.
#[test]
fn the_rows_of_the_table_agree_with_themselves() {
    fn rows(all: &'static [KeySpec], at: &str) {
        for (i, r) in all.iter().enumerate() {
            assert!(!r.doc.is_empty(), "{at} {}: no line of documentation", r.name);
            if let Some(v) = r.preset_value(crate::run::registry::keys::Version::NEWEST) {
                assert!(r.check(&v).is_ok(), "{at} {}: its default {v} is refused", r.name);
            }
            assert!(!all[..i].iter().any(|q| q.name == r.name && q.only == r.only), "{at} {} twice", r.name);
            rows(r.keys, &format!("{at}.{}", r.name));
        }
    }
    for reg in [Registry::builtin(), builtin::gh(), builtin::sgb()] {
        for t in reg.section_tables() {
            rows(reg.section_entry(t).unwrap().keys, t);
        }
        for k in reg.initial_data_kinds() {
            rows(reg.initial_data_entry(k).unwrap().keys, k);
        }
        for k in reg.observer_kinds() {
            rows(reg.observer_entry(k).unwrap().keys, k);
        }
    }
    // (the words of a key by the path of its table)
    let words = |table: &str, key: &str| {
        let mut parts = table.split('.');
        let first = Registry::builtin().section_entry(parts.next().unwrap()).unwrap().keys;
        let keys = parts.fold(first, |keys, p| keys.iter().find(|r| r.name == p).unwrap().keys);
        keys.iter().find(|r| r.name == key).unwrap().words
    };
    assert_eq!(words("fluid.eos", "name"), crate::hydro::eos::builtin_names());
    use crate::hydro::{fluid3d::FailedRecovery, fluid_cells::{Coupling, Prolongation}, fluid_scheme, mhd::OuterPotential};
    use crate::spacetime::{dissipation_weight::DissipationWeight, z4c};
    let known: [(&str, &str, fn(&str) -> bool); 12] = [
        ("fluid", "reconstruction", |w| fluid_scheme::Reconstruction::parse(w).is_some()),
        ("fluid", "riemann", |w| fluid_scheme::Riemann::parse(w).is_some()),
        ("fluid", "coupling", |w| Coupling::parse(w).is_some()),
        ("fluid", "prolongation", |w| Prolongation::parse(w).is_some()),
        ("fluid.magnetic", "outer_boundary", |w| OuterPotential::parse(w).is_some()),
        ("fluid.eos", "name", |w| crate::hydro::eos::PiecewisePolytrope::builtin(w).is_ok()),
        ("fluid.atmosphere", "failed_recovery", |w| FailedRecovery::parse(w).is_some()),
        ("grid.adaptive", "criterion", |w| crate::mesh::refinement_tree::RefineCriterion::parse(w).is_ok()),
        ("gauge", "lapse", |w| z4c::Lapse::parse(w).is_some()),
        ("evolution", "formulation", |w| w == "gh" || z4c::Formulation::parse(w).is_some()),
        ("evolution", "ricci_gamma", |w| z4c::RicciGamma::parse(w).is_some()),
        ("evolution", "dissipation_weight", |w| DissipationWeight::parse(w).is_some()),
    ];
    for (table, key, parse) in known {
        assert!(words(table, key).iter().all(|w| parse(w)) && !words(table, key).is_empty(), "[{table}] {key}");
    }
}
