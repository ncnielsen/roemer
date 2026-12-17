use super::*;
use crate::runfile::{parse, parse_with, OBSERVER_KEYS, OBSERVER_KINDS};

const FLAT: &str = r#"
format = 2
[grid]
spacing = 0.5
points = 17
[initial_data]
kind = "flat"
[evolution]
t_end = 1.0
"#;

/// The built-in observers are those of `OBSERVER_KEYS`, with the same keys and types, in the same order.
#[test]
fn builtin_observers_match_the_key_table() {
    let r = Registry::builtin();
    assert_eq!(r.observer_kinds(), OBSERVER_KINDS.to_vec());
    for (kind, keys) in OBSERVER_KEYS {
        let e = r.observer_entry(kind).unwrap();
        assert!(e.build.is_none());
        assert_eq!(e.keys.iter().map(|k| (k.name, k.ty)).collect::<Vec<_>>(), keys.to_vec(), "{kind}");
    }
    assert_eq!(r.initial_data_kinds(), ["flat", "punctures", "tov", "stars", "xcts", "lorene"]);
    assert_eq!(r.section_tables(), ["grid", "initial_data", "gauge", "evolution", "fluid", "observe"]);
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
    assert!(e.starts_with("unknown section or key 'evolutoin'; did you mean 'evolution'?"), "{e}");
    let e = parse(&format!("{FLAT}[[observe]]\nkind = \"constraint\"\n")).unwrap_err();
    assert!(e.contains("[[observe 1]] kind: 'constraint'; did you mean 'constraints'? (one of constraints, adm"), "{e}");
    let e = parse(&format!("{FLAT}[[observe]]\nkind = \"adm\"\nradiu = 3.0\n")).unwrap_err();
    assert!(e.contains("unknown key 'radiu'; did you mean 'radius'?"), "{e}");
}

/// A toy extension's pieces, registered by hand.
struct Dust;
impl InitialData for Dust {
    fn describe(&self) -> String {
        "flat space, by an extension".into()
    }
    fn fill_tree(&self, r: &mut RefinedTree, _cx: &FillCx) -> Result<(), String> {
        r.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
        Ok(())
    }
    fn positions(&self) -> Vec<[f64; 3]> {
        vec![[0.0; 3]]
    }
}
fn dust(t: &toml::Table) -> Result<Box<dyn InitialData>, String> {
    match t.get("amount").and_then(|v| v.as_float()) {
        Some(a) if a < 0.0 => Err(format!("amount = {a}: use a non-negative amount")),
        _ => Ok(Box::new(Dust)),
    }
}
const DUST_KEYS: &[KeySpec] = &[KeySpec { name: "amount", ty: KeyType::Number, doc: "how much" }];
const DUST: InitialDataEntry = InitialDataEntry { kind: "dust", keys: DUST_KEYS, systems: &[SystemKind::VacuumTree], gpu: false, doc: "toy", build: Some(dust) };

fn with_dust(owner: &'static str) -> Registry {
    let mut r = Registry::builtin().clone();
    r.as_owner(owner, |r| r.initial_data(DUST)).unwrap();
    r
}

#[test]
fn duplicates_name_both_owners() {
    let mut r = with_dust("ext-a");
    let e = r.as_owner("ext-b", |r| r.initial_data(DUST)).unwrap_err();
    assert_eq!(e, "initial data kind 'dust' is registered twice: by ext-a and by ext-b");
    let e = r.as_owner("ext-b", |r| r.initial_data(InitialDataEntry { kind: "punctures", ..DUST })).unwrap_err();
    assert_eq!(e, "initial data kind 'punctures' is registered twice: by roemer and by ext-b");
    let e = r.as_owner("ext-b", |r| r.observer(ObserverEntry { kind: "adm", keys: &[], systems: &[SystemKind::VacuumTree], requires: &[], doc: "", build: None })).unwrap_err();
    assert!(e.contains("'adm' is registered twice: by roemer and by ext-b"), "{e}");
    let e = r.as_owner("ext-b", |r| r.section(SectionEntry { table: "gauge", keys: &[], systems: &[SystemKind::VacuumTree], gpu: false, doc: "", build: None })).unwrap_err();
    assert!(e.contains("run-file table 'gauge' is registered twice: by roemer and by ext-b"), "{e}");
    // an extension's entry has a builder; names are plain keys
    let e = r.as_owner("ext-b", |r| r.initial_data(InitialDataEntry { kind: "ash", build: None, ..DUST })).unwrap_err();
    assert!(e.contains("needs a build function"), "{e}");
    let e = r.as_owner("ext-b", |r| r.initial_data(InitialDataEntry { kind: "Ash Cloud", ..DUST })).unwrap_err();
    assert!(e.contains("lower-case"), "{e}");
    assert_eq!(r.pieces_of("ext-a"), ["initial data kind \"dust\": toy (keys: amount)"]);
}

#[test]
fn an_extension_kind_parses_with_its_registry_only() {
    let text = FLAT.replace("kind = \"flat\"", "kind = \"dust\"\namount = 2.0");
    // without the extension: not a kind (0.9 kept unknown kinds unparsed and refused them when run)
    let e = parse(&text).unwrap_err();
    assert!(e.contains("[initial_data] kind = \"dust\": not a kind this program knows"), "{e}");
    let r = with_dust("ext-a");
    let rf = parse_with(&text, &r).unwrap();
    assert!(matches!(&rf.initial_data, InitialDataSpec::Other { kind, table } if kind == "dust" && table.get("amount").and_then(|v| v.as_float()) == Some(2.0)));
    // its keys and its own checks, when the file is read
    let e = parse_with(&text.replace("amount", "amont"), &r).unwrap_err();
    assert!(e.contains("[initial_data] dust: unknown key 'amont'; did you mean 'amount'?"), "{e}");
    let e = parse_with(&text.replace("amount = 2.0", "amount = \"lots\""), &r).unwrap_err();
    assert!(e.contains("amount must be a number"), "{e}");
    let e = parse_with(&text.replace("2.0", "-1.0"), &r).unwrap_err();
    assert_eq!(e, "[initial_data] dust: amount = -1: use a non-negative amount");
    // no GPU unless the entry says so
    let e = parse_with(&text.replace("t_end = 1.0", "t_end = 1.0\ndevice = \"gpu\""), &r).unwrap_err();
    assert!(e.contains("run on the processor only"), "{e}");
    // the description and the boxes (chains around its objects)
    assert!(r.describe(&rf).contains("; initial data: flat space, by an extension"), "{}", r.describe(&rf));
    let chains = parse_with(&text.replace("points = 17", "points = 17\nlevels = 2\nchains_from = 1"), &r).unwrap();
    let tree = r.build(&chains).unwrap();
    assert_eq!(tree.levels[1].len(), 1);
}

/// Files that 0.9 read parse to the same values (and print the same `Debug` form) with or without extensions.
#[test]
fn files_without_extension_pieces_parse_the_same() {
    let r = with_dust("ext-a");
    for text in [FLAT.to_string(), format!("{FLAT}[[observe]]\nkind = \"adm\"\nradius = 3.0\n")] {
        let a = parse(&text).unwrap();
        let b = parse_with(&text, &r).unwrap();
        assert_eq!(a, b);
        assert_eq!(format!("{a:?}"), format!("{b:?}"));
        assert!(!format!("{a:?}").contains("sections"));
    }
}

#[test]
fn two_extensions_claiming_a_file_is_an_error() {
    struct A(&'static str);
    impl crate::extension::Extension for A {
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
    let exts: [&dyn crate::extension::Extension; 2] = [&a, &b];
    assert!(crate::extension::claimant(&exts, "format = 9").unwrap().is_none());
    assert_eq!(crate::extension::claimant(&exts[..1], "format = 1").unwrap().map(|e| e.name()), Some("one"));
    let e = crate::extension::claimant(&exts, "format = 1").err().unwrap();
    assert!(e.contains("two extensions read this file: one and two"), "{e}");
    // an extension's default check: it reads no files of its own
    assert!(crate::extension::Extension::check(&a, "x", "").unwrap_err().contains("reads no run files of its own"));
}
