//! The files in `every_key/` use, together, every key of the present format: a key that is renamed, dropped or refused by
//! mistake shows here. What the keys are is asked of the table of keys ([`crate::run::registry::table`]).

use crate::run::registry::{builtin, KeySpec, Registry};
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
    ("gh_harmonic_hole", include_str!("every_key/gh_harmonic_hole.toml")),
    ("gh_hole", include_str!("every_key/gh_hole.toml")),
    ("gh_hole_sixth_order", include_str!("every_key/gh_hole_sixth_order.toml")),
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
    ("star_sly", include_str!("every_key/star_sly.toml")),
    ("star_table", include_str!("every_key/star_table.toml")),
    ("star_xcts", include_str!("every_key/star_xcts.toml")),
    ("stars_fuka", include_str!("every_key/stars_fuka.toml")),
    ("stars_lorene", include_str!("every_key/stars_lorene.toml")),
    ("stars_piecewise", include_str!("every_key/stars_piecewise.toml")),
    ("stars_polytrope", include_str!("every_key/stars_polytrope.toml")),
];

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

/// The table's name in the list of keys: that of its kind for initial data and observers, whose keys differ by kind. (The numbers of a
/// machine are the same keys for every reader.)
fn place(reader: &str, path: &[String], kind: Option<&str>) -> String {
    let reader = if path.len() > 1 && path[1] == "machine" { "every" } else { reader };
    format!("{reader} [{}{}]", path.join("."), kind.map(|k| format!(" {k}")).unwrap_or_default())
}

/// The key's name in both lists: what every reader or every kind of observer has alike counts once.
fn once(key: String) -> String {
    match key.split_once(' ') {
        Some((_, rest)) if rest.starts_with("[device] machine") => format!("every {rest}"),
        Some((_, rest)) if rest.starts_with("[observe ") && rest.ends_with("] name") => "every [observe] name".into(),
        _ => key,
    }
}

/// The keys of `rows` and of the tables in them.
fn keys(reader: &str, path: &[String], kind: Option<&str>, rows: &[KeySpec], out: &mut BTreeSet<String>) {
    for r in rows {
        out.insert(format!("{} {}", place(reader, path, kind), r.name));
        keys(reader, &[path, &[r.name.to_string()]].concat(), kind, r.keys, out);
    }
}

/// Every key that a reader's registry holds.
fn known(reader: &str, reg: &Registry) -> BTreeSet<String> {
    let mut out = BTreeSet::new();
    let own = |table: &str| [table.to_string()];
    let common = |table: &str| reg.section_entry(table).map_or(&[][..], |e| e.keys);
    for t in reg.section_tables().into_iter().filter(|t| !["initial_data", "observe"].contains(t)) {
        keys(reader, &own(t), None, common(t), &mut out);
    }
    for k in reg.initial_data_kinds() {
        [common("initial_data"), reg.initial_data_entry(k).unwrap().keys].iter().for_each(|rows| keys(reader, &own("initial_data"), Some(k), rows, &mut out));
    }
    for k in reg.observer_kinds() {
        [common("observe"), reg.observer_entry(k).unwrap().keys].iter().for_each(|rows| keys(reader, &own("observe"), Some(k), rows, &mut out));
    }
    out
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
    let (mut used, mut bad) = (BTreeSet::new(), Vec::new());
    for (name, text) in FILES {
        if let Err(e) = parse(text)
            && !read_as_far_as_the_table(&e)
        {
            bad.push(format!("{name}: {e}"));
        }
        let root: toml::Table = text.parse().unwrap();
        let reader = match (root["system"].as_str(), root["evolution"].get("formulation").and_then(|f| f.as_str())) {
            (_, Some("gh")) => "gh",
            (Some("scalar_gauss_bonnet"), _) => "sgb",
            _ => "main",
        };
        let mut all = Vec::new();
        tables(reader, &root, &[], None, &mut all);
        for (path, place, keys) in all {
            used.extend(keys.iter().map(|k| once(format!("{place} {k}"))));
            let kind = if path.first().is_some_and(|p| p == "observe") { place.rsplit([' ', ']']).nth(1).unwrap_or_default() } else { "" };
            let e = parse(&with_unknown_key(&root, &path, kind)).expect_err("an unknown key");
            if read_as_far_as_the_table(&e) {
                continue;
            }
            if !e.contains("no_such_key") {
                bad.push(format!("{name}: an unknown key in {place} is not refused by name: {e}"));
            }
        }
    }
    let readers = [("main", Registry::builtin()), ("gh", builtin::gh()), ("sgb", builtin::sgb())];
    let known: BTreeSet<String> = readers.iter().flat_map(|(name, r)| known(name, r)).map(once).filter(|k| !ALWAYS_REFUSED.contains(&k.as_str())).collect();
    let missing: Vec<_> = known.difference(&used).cloned().collect();
    assert!(bad.is_empty() && missing.is_empty(), "keys in no file of every_key/:\n{}\n\nfiles:\n{}", missing.join("\n"), bad.join("\n"));
    println!("{} files, {} keys", FILES.len(), known.len());
}
