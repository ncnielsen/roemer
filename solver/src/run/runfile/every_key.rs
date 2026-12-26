//! The files in `every_key/` use, together, every key of the present format: a key that is renamed, dropped or refused by
//! mistake shows here. What the keys are is asked of the program: the registry's entries, and, for every table at any
//! depth, the list in the refusal of an unknown key.

use crate::run::registry::Registry;
use std::collections::BTreeSet;

const FILES: &[(&str, &str)] = &[
    ("boson_star", include_str!("every_key/boson_star.toml")),
    ("boson_star_self_interacting", include_str!("every_key/boson_star_self_interacting.toml")),
    ("cosmology_bump", include_str!("every_key/cosmology_bump.toml")),
    ("cosmology_flrw", include_str!("every_key/cosmology_flrw.toml")),
    ("cosmology_spectrum", include_str!("every_key/cosmology_spectrum.toml")),
    ("flat", include_str!("every_key/flat.toml")),
    ("gh_flat", include_str!("every_key/gh_flat.toml")),
    ("gh_gauge_wave", include_str!("every_key/gh_gauge_wave.toml")),
    ("gh_hole", include_str!("every_key/gh_hole.toml")),
    ("gh_linear_wave", include_str!("every_key/gh_linear_wave.toml")),
    ("hole_adaptive", include_str!("every_key/hole_adaptive.toml")),
    ("hole_followed", include_str!("every_key/hole_followed.toml")),
    ("hole_fuka", include_str!("every_key/hole_fuka.toml")),
    ("holes_spectral", include_str!("every_key/holes_spectral.toml")),
    ("holes_xcts", include_str!("every_key/holes_xcts.toml")),
    ("proca_star", include_str!("every_key/proca_star.toml")),
    ("sgb_hole", include_str!("every_key/sgb_hole.toml")),
    ("star_leakage", include_str!("every_key/star_leakage.toml")),
    ("star_magnetic_amplitude", include_str!("every_key/star_magnetic_amplitude.toml")),
    ("star_magnetic_energy", include_str!("every_key/star_magnetic_energy.toml")),
    ("star_magnetised", include_str!("every_key/star_magnetised.toml")),
    ("star_table", include_str!("every_key/star_table.toml")),
    ("star_xcts", include_str!("every_key/star_xcts.toml")),
    ("stars_fuka", include_str!("every_key/stars_fuka.toml")),
    ("stars_lorene", include_str!("every_key/stars_lorene.toml")),
    ("stars_piecewise", include_str!("every_key/stars_piecewise.toml")),
    ("stars_polytrope", include_str!("every_key/stars_polytrope.toml")),
];

/// Names the lists of refusals still show, but a file of the present format cannot use (the reader puts them in itself).
const OF_FORMAT_2: &[&str] = &["main [initial_data lorene] rho_atm", "main [initial_data lorene] initial_gauge"];

/// Keys these readers know only to refuse them with the reason: such runs use whole boxes on the first card.
const ALWAYS_REFUSED: &[&str] = &["gh [device] block_points", "sgb [device] block_points"];

fn parse(text: &str) -> Result<(), String> {
    if crate::spacetime::gh::runfile::is_gh(text) {
        crate::spacetime::gh::runfile::parse(text).map(|_| ())
    } else if crate::spacetime::sgb::runfile::is_sgb(text) {
        crate::spacetime::sgb::runfile::parse(text).map(|_| ())
    } else {
        super::parse(text).map(|_| ()).map_err(|e| e.to_string())
    }
}

/// The reader opens a table of the equation of state while it reads: such a file is read as far as that.
fn read_as_far_as_the_table(e: &str) -> bool {
    e.contains("no-such-file.h5") && e.contains("No such file or directory")
}

/// The table's name in the list of keys: that of its kind for initial data and observers, whose keys differ by kind.
fn place(reader: &str, path: &[String], kind: Option<&str>) -> String {
    format!("{reader} [{}{}]", path.join("."), kind.map(|k| format!(" {k}")).unwrap_or_default())
}

/// Every table of a file: its path, its place in the list and its keys.
fn tables(reader: &str, t: &toml::Table, path: &[String], kind: Option<&str>, out: &mut Vec<(Vec<String>, String, Vec<String>)>) {
    let own = match path.first().map(String::as_str) {
        Some("initial_data" | "observe") if path.len() == 1 => t.get("kind").and_then(|k| k.as_str()),
        Some("initial_data") => kind,
        _ => None,
    };
    out.push((path.to_vec(), place(reader, path, own), t.keys().cloned().collect()));
    for (k, v) in t {
        let below = [path, std::slice::from_ref(k)].concat();
        match v {
            toml::Value::Table(b) => tables(reader, b, &below, own, out),
            toml::Value::Array(a) => a.iter().filter_map(|b| b.as_table()).for_each(|b| tables(reader, b, &below, own, out)),
            _ => {}
        }
    }
}

/// An unknown key put into the first table at `path` (into the array entry of `kind` for observers).
fn with_unknown_key(t: &toml::Table, path: &[String], kind: &str) -> String {
    let mut t = t.clone();
    fn put(t: &mut toml::Table, path: &[String], kind: &str) {
        let Some((k, rest)) = path.split_first() else {
            t.insert("no_such_key".into(), toml::Value::Integer(1));
            return;
        };
        match t.get_mut(k).expect("the path") {
            toml::Value::Table(b) => put(b, rest, kind),
            toml::Value::Array(a) => {
                let b = a.iter_mut().filter_map(|b| b.as_table_mut()).find(|b| k != "observe" || b.get("kind").and_then(|v| v.as_str()) == Some(kind)).expect("an entry");
                put(b, rest, kind)
            }
            _ => panic!("{k} is no table"),
        }
    }
    put(&mut t, path, kind);
    toml::to_string(&t).unwrap()
}

#[test]
fn every_key_of_the_format_is_used_and_read() {
    let (mut used, mut known, mut bad) = (BTreeSet::new(), BTreeSet::new(), Vec::new());
    for (name, text) in FILES {
        if let Err(e) = parse(text)
            && !read_as_far_as_the_table(&e)
        {
            bad.push(format!("{name}: {e}"));
        }
        let root: toml::Table = text.parse().unwrap();
        let reader = match root["evolution"].get("formulation").and_then(|f| f.as_str()) {
            Some(f @ ("gh" | "sgb")) => f,
            _ => "main",
        };
        let mut all = Vec::new();
        tables(reader, &root, &[], None, &mut all);
        for (path, place, keys) in all {
            used.extend(keys.iter().map(|k| format!("{place} {k}")));
            let kind = if path.first().is_some_and(|p| p == "observe") { place.rsplit([' ', ']']).nth(1).unwrap_or_default() } else { "" };
            let e = parse(&with_unknown_key(&root, &path, kind)).expect_err("an unknown key");
            if read_as_far_as_the_table(&e) {
                continue;
            }
            // "… no_such_key … (allowed: a, b)", with "known:", "tables:" or nothing before the list
            match e.split_once("no_such_key").and_then(|(_, r)| r.split_once('(')) {
                Some((_, list)) => {
                    let list = list.split(')').next().unwrap();
                    let list = ["allowed: ", "known: ", "tables: "].iter().find_map(|w| list.strip_prefix(w)).unwrap_or(list);
                    known.extend(list.split(", ").map(|k| format!("{place} {k}")).filter(|k| !OF_FORMAT_2.iter().chain(ALWAYS_REFUSED).any(|x| x == k)));
                }
                None => bad.push(format!("{name}: an unknown key in {place} is not refused by name: {e}")),
            }
        }
    }
    // the kinds and tables of the registry, so that a new one without a file here is found
    let r = Registry::builtin();
    let kinds = r.initial_data_kinds().into_iter().map(|k| ("initial_data", k)).chain(r.observer_kinds().into_iter().map(|k| ("observe", k)));
    known.extend(kinds.map(|(t, k)| format!("main [{t} {k}] kind")));
    for t in r.section_tables() {
        if let Some(e) = r.section_entry(t).filter(|_| !["initial_data", "observe"].contains(&t)) {
            known.extend(e.keys.iter().map(|k| format!("main [{t}] {}", k.name)));
        }
    }
    let missing: Vec<_> = known.difference(&used).cloned().collect();
    assert!(bad.is_empty() && missing.is_empty(), "keys in no file of every_key/:\n{}\n\nfiles:\n{}", missing.join("\n"), bad.join("\n"));
    println!("{} files, {} keys", FILES.len(), known.len());
}
