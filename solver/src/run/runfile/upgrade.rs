//! The upgrade of run files from format 2 to format 3: key renames and moves, done on the
//! text with its comments kept ([`upgrade_2_to_3`]). The parser reads a format-2 file through it ([`super::parse_with`]),
//! so a format-2 file and its upgrade are the same run: the same parsed [`super::RunFile`], and so the same checkpoint
//! identities (versions 1 and 2), which are computed from the parsed meaning, never from the text.
//!
//! What moves ([`MOVES`] lists every key, for the messages that name a key's new place):
//!
//! | format 2 | format 3 |
//! |---|---|
//! | `[gauge] scheme` | `[evolution] formulation` |
//! | `[gauge] kappa1`, `kappa2` | `[evolution.damping] kappa1`, `kappa2` |
//! | `[gauge] initial_lapse` and `[initial_data] initial_gauge` | one key, `[gauge] initial`: `"one"`, `"pre-collapsed"` or `"from-data"` |
//! | `[initial_data] rho_atm` (tov, stars, lorene, fuka), `[initial_data.star] rho_atm` (xcts) | `[fluid.atmosphere] rho_atm` |
//! | `[grid] adaptive = true` and its keys | the table `[grid.adaptive]` (`regrid_every` → `every`, `regrid_from` → `from`) |
//! | `[grid] chains_from`, `chain_points`, `common_points` | `[grid.chains] from`, `points`, `common_points` |
//! | `[initial_data] velocity` (tov) | `[initial_data] radial_velocity` |
//! | `[[initial_data.black_hole]]` (xcts) | `[[initial_data.puncture]]`, as for `kind = "punctures"` |
//! | `[evolution] device` | `[device] kind` (not part of the checkpoint identity) |
//! | `[device] out_of_core` | `[device] ram_expansion` (not part of the checkpoint identity) |
//! | `[evolution] fluid_excision_lapse` (the name of 0.7 and 0.8) | `[fluid] excision_lapse` |
//!
//! Two combinations of format 2 have no format-3 spelling, because they mean nothing: `[gauge] initial_lapse =
//! "pre-collapsed"` with the lapse and shift taken from the data (xcts, lorene, fuka), and `[grid] chain_points` without
//! `chains_from`. Both were part of the checkpoint identity, so a format-2 file is still read with them ([`Compat`],
//! the identity unchanged), and the upgraded text leaves them out with a note.
//!
//! A format-3 file with a key under its former name ([`RENAMED`]) is refused with the new name; [`rename_in_3`]
//! rewrites it.

use toml_edit::{DocumentMut, Item, Key, Table, TableLike};

/// A key's place in format 2 and in format 3 (`section`, `key`; a key of `""` is the section itself).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct KeyMove {
    pub from: (&'static str, &'static str),
    pub to: (&'static str, &'static str),
}

const fn mv(fs: &'static str, fk: &'static str, ts: &'static str, tk: &'static str) -> KeyMove {
    KeyMove { from: (fs, fk), to: (ts, tk) }
}

/// Every key that format 3 moved or renamed.
pub const MOVES: &[KeyMove] = &[
    mv("gauge", "scheme", "evolution", "formulation"),
    mv("gauge", "kappa1", "evolution.damping", "kappa1"),
    mv("gauge", "kappa2", "evolution.damping", "kappa2"),
    mv("gauge", "initial_lapse", "gauge", "initial"),
    mv("initial_data", "initial_gauge", "gauge", "initial"),
    mv("initial_data", "rho_atm", "fluid.atmosphere", "rho_atm"),
    mv("initial_data.star", "rho_atm", "fluid.atmosphere", "rho_atm"),
    mv("initial_data", "velocity", "initial_data", "radial_velocity"),
    mv("initial_data", "black_hole", "initial_data", "puncture"),
    mv("grid", "adaptive", "grid.adaptive", ""),
    mv("grid", "regrid_every", "grid.adaptive", "every"),
    mv("grid", "regrid_from", "grid.adaptive", "from"),
    mv("grid", "criterion", "grid.adaptive", "criterion"),
    mv("grid", "threshold", "grid.adaptive", "threshold"),
    mv("grid", "buffer", "grid.adaptive", "buffer"),
    mv("grid", "min_box", "grid.adaptive", "min_box"),
    mv("grid", "max_box", "grid.adaptive", "max_box"),
    mv("grid", "max_boxes", "grid.adaptive", "max_boxes"),
    mv("grid", "efficiency", "grid.adaptive", "efficiency"),
    mv("grid", "puncture_points", "grid.adaptive", "puncture_points"),
    mv("grid", "chains_from", "grid.chains", "from"),
    mv("grid", "chain_points", "grid.chains", "points"),
    mv("grid", "common_points", "grid.chains", "common_points"),
    mv("evolution", "device", "device", "kind"),
    mv("device", "out_of_core", "device", "ram_expansion"),
    mv("evolution", "fluid_excision_lapse", "fluid", "excision_lapse"),
];

/// Keys renamed within format 3: a file with the former name is refused with the new one, and
/// `roemer upgrade` rewrites it ([`rename_in_3`]).
pub const RENAMED: &[KeyMove] = &[mv("device", "out_of_core", "device", "ram_expansion")];

/// The error for a format-3 file that has a key under its former name ([`RENAMED`]).
pub(crate) fn former_name(root: &toml::Table) -> Result<(), String> {
    for m in RENAMED {
        if root.get(m.from.0).and_then(|t| t.as_table()).is_some_and(|t| t.contains_key(m.from.1)) {
            return Err(format!("[{}] {} is now called {} (`roemer upgrade FILE` rewrites the file)", m.from.0, m.from.1, m.to.1));
        }
    }
    Ok(())
}

/// The text of a format-3 run file with its keys under their present names ([`RENAMED`]), its comments kept; None when
/// there is nothing to rename. The run is the same, and so are its checkpoint identities.
pub fn rename_in_3(text: &str) -> Result<Option<String>, String> {
    let mut doc: DocumentMut = text.parse().map_err(|e| format!("TOML: {e}"))?;
    let root = doc.as_table_mut();
    let mut renamed = false;
    for m in RENAMED {
        let has = |root: &Table, k: &str| table(root, &[m.from.0]).is_some_and(|t| t.contains_key(k));
        if has(root, m.from.1) {
            if has(root, m.to.1) {
                return Err(format!("[{}] has both {} and {}, its present name: take the first out", m.from.0, m.from.1, m.to.1));
            }
            rename(root, &[m.from.0], m.from.1, m.to.1);
            renamed = true;
        }
    }
    Ok(renamed.then(|| doc.to_string()))
}

/// For a key that format 3 does not know in `section`: where format 3 has it, as a clause for the error message
/// (empty when the key was not moved).
pub fn hint(section: &str, key: &str) -> String {
    match MOVES.iter().find(|m| m.from == (section, key)) {
        Some(m) if m.to.1.is_empty() => format!("; format 3 has it as the table [{}] (roemer upgrade converts a format-2 file)", m.to.0),
        Some(m) => format!("; format 3 has it as [{}] {} (roemer upgrade converts a format-2 file)", m.to.0, m.to.1),
        None => String::new(),
    }
}

/// What a format-2 file says that format 3 cannot (see the module's description): applied to the parsed file, so that
/// a format-2 file reads exactly as before.
#[derive(Clone, Debug, Default, PartialEq)]
pub(crate) struct Compat {
    /// `[gauge] initial_lapse = "pre-collapsed"` with the data's lapse and shift (no effect on the run).
    pub pre_collapsed_with_data_gauge: bool,
    /// `[grid] chain_points` without `chains_from` (no effect on the run).
    pub chain_points: Option<usize>,
}

/// A format-2 file upgraded to format 3.
#[derive(Clone, Debug)]
pub struct Upgraded {
    /// The format-3 text, with the file's comments.
    pub text: String,
    /// What was left out because format 3 cannot say it (each a line for the user); usually none.
    pub notes: Vec<String>,
    pub(crate) compat: Compat,
}

/// Upgrade the text of a format-2 run file to format 3 (see the module's description), keeping its comments and the
/// order of its tables. Keys that are wrong in format 2 are left where they are, so that reading the result gives the
/// error (naming the key's place in format 3).
pub fn upgrade_2_to_3(text: &str) -> Result<Upgraded, String> {
    let mut doc: DocumentMut = text.parse().map_err(|e| format!("TOML: {e}"))?;
    match doc.get("format").and_then(Item::as_integer) {
        Some(2) => {}
        Some(f) => return Err(format!("format = {f}: the upgrade reads format 2")),
        None => return Err("format = 2 is missing".into()),
    }
    let mut notes = Vec::new();
    let mut compat = Compat::default();
    let root = doc.as_table_mut();
    if let Some(v) = root.get_mut("format").and_then(Item::as_value_mut) {
        let decor = v.decor().clone();
        *v = 3.into();
        *v.decor_mut() = decor;
    }
    // new top-level tables go right after [evolution] (the tables are shown sorted by position, stably), set off as the
    // file sets off its tables
    let after_evolution = root.get("evolution").and_then(Item::as_table).and_then(Table::position);
    let top = Style { blank_lines: text.contains("\n\n["), position: after_evolution };
    let sub = Style { position: None, ..top };
    let kind = root.get("initial_data").and_then(|i| i.get("kind")).and_then(Item::as_str).unwrap_or("").to_string();
    let data_gauge = matches!(kind.as_str(), "xcts" | "lorene" | "fuka");

    // [gauge] scheme, kappa1, kappa2 → [evolution] formulation, [evolution.damping]
    if has_table(root, "evolution") {
        if let Some(e) = take(root, &["gauge"], "scheme") {
            put(root, &["evolution"], "formulation", e, At::Front, sub);
        }
        for k in ["kappa1", "kappa2"] {
            if let Some(e) = take(root, &["gauge"], k) {
                put(root, &["evolution", "damping"], k, e, At::End, sub);
            }
        }
        // [evolution] device → [device] kind
        if let Some(e) = take(root, &["evolution"], "device") {
            put(root, &["device"], "kind", e, At::End, top);
        }
        // [evolution] fluid_excision_lapse → [fluid] excision_lapse (both given: left, for the error)
        let in_fluid = table(root, &["fluid"]).is_some_and(|f| f.contains_key("excision_lapse"));
        if !in_fluid && let Some(e) = take(root, &["evolution"], "fluid_excision_lapse") {
            put(root, &["fluid"], "excision_lapse", e, At::Front, top);
        }
    }

    // [device] out_of_core → ram_expansion
    rename(root, &["device"], "out_of_core", "ram_expansion");

    // one initial-gauge key: [gauge] initial
    let lapse = table(root, &["gauge"]).and_then(|g| g.get("initial_lapse")).and_then(Item::as_str).map(str::to_string);
    let lapse_ok = matches!(lapse.as_deref(), None | Some("one" | "pre-collapsed"));
    let given_gauge = table(root, &["initial_data"]).and_then(|t| t.get("initial_gauge")).and_then(Item::as_str).map(str::to_string);
    let gauge_ok = match given_gauge.as_deref() {
        None => true,
        Some(g) => data_gauge && (g == kind || g == "standard"),
    };
    if lapse_ok && gauge_ok {
        let from_data = data_gauge && given_gauge.as_deref() != Some("standard");
        let old_lapse = take(root, &["gauge"], "initial_lapse");
        let old_gauge = take(root, &["initial_data"], "initial_gauge");
        // the comment of either key goes with the new one (initial_lapse's, when both are given)
        let (key, item) = match (old_lapse, old_gauge) {
            (Some(l), _) => l,
            (None, Some(g)) => g,
            (None, None) => (Key::new("initial"), Item::None),
        };
        let value = if from_data {
            if lapse.as_deref() == Some("pre-collapsed") {
                compat.pre_collapsed_with_data_gauge = true;
                notes.push(format!("[gauge] initial_lapse = \"pre-collapsed\" has no effect with the lapse and shift of the data (kind = \"{kind}\"): format 3 leaves it out (it was part of the checkpoint identity, so a checkpoint of this file resumes only with the format-2 file)"));
            }
            // written only when the file named the data's gauge (FUKA's table keeps the key as given)
            given_gauge.is_some().then_some("from-data")
        } else {
            match lapse.as_deref() {
                Some(l) => Some(l),
                // the default of format 3 for these kinds is the data's gauge: say "one"
                None if data_gauge => Some("one"),
                None => None,
            }
        };
        if let Some(v) = value {
            let mut item = item;
            set_str(&mut item, v);
            put(root, &["gauge"], "initial", (Key::new("initial").with_leaf_decor(key.leaf_decor().clone()), item), At::Front, top);
        }
    } else if lapse_ok && let Some(e) = take(root, &["gauge"], "initial_lapse") {
        // a wrong initial_gauge stays in [initial_data], for the error
        put(root, &["gauge"], "initial", e, At::Front, top);
    }

    // rho_atm → [fluid.atmosphere] rho_atm
    let rho_from: Option<&[&str]> = match kind.as_str() {
        "tov" | "stars" | "lorene" | "fuka" => Some(&["initial_data"]),
        "xcts" => Some(&["initial_data", "star"]),
        _ => None,
    };
    if let Some(from) = rho_from {
        let in_atm = table(root, &["fluid", "atmosphere"]).is_some_and(|a| a.contains_key("rho_atm"));
        if !in_atm && let Some(e) = take(root, from, "rho_atm") {
            put(root, &["fluid", "atmosphere"], "rho_atm", e, At::Front, top);
        }
    }
    // tov: velocity → radial_velocity; xcts: [[initial_data.black_hole]] → [[initial_data.puncture]]
    let renames: &[(&'static str, &'static str)] = match kind.as_str() {
        "tov" => &[("velocity", "radial_velocity")],
        "xcts" => &[("black_hole", "puncture")],
        _ => &[],
    };
    for (old, new) in renames {
        rename(root, &["initial_data"], old, new);
    }

    // [grid]: adaptive refinement and chains of boxes as tables of their own
    if let Some(grid) = root.get_mut("grid").and_then(Item::as_table_mut) {
        upgrade_grid(grid, sub, &mut notes, &mut compat);
    }

    // a [gauge] left without keys (and without comments) goes
    if root.get("gauge").and_then(Item::as_table).is_some_and(|g| g.is_empty() && !g.decor().prefix().and_then(|p| p.as_str()).unwrap_or("").contains('#')) {
        root.remove("gauge");
    }
    Ok(Upgraded { text: doc.to_string(), notes, compat })
}

/// `[grid]`'s keys of adaptive refinement and of chains of boxes into `[grid.adaptive]` and `[grid.chains]`.
fn upgrade_grid(grid: &mut Table, style: Style, notes: &mut Vec<String>, compat: &mut Compat) {
    const ADAPTIVE: [(&str, &str); 10] = [
        ("regrid_every", "every"),
        ("criterion", "criterion"),
        ("threshold", "threshold"),
        ("regrid_from", "from"),
        ("buffer", "buffer"),
        ("min_box", "min_box"),
        ("max_box", "max_box"),
        ("max_boxes", "max_boxes"),
        ("efficiency", "efficiency"),
        ("puncture_points", "puncture_points"),
    ];
    match grid.get("adaptive").and_then(Item::as_bool) {
        Some(true) => {
            let (key, _) = grid.remove_entry("adaptive").expect("adaptive");
            let mut t = Table::new();
            carry_comments(&key, &mut t, style);
            // in the file's order
            let keys: Vec<String> = grid.iter().map(|(k, _)| k.to_string()).filter(|k| ADAPTIVE.iter().any(|(o, _)| o == k)).collect();
            for old in keys {
                let new = ADAPTIVE.iter().find(|(o, _)| *o == old).map(|(_, n)| *n).expect("an adaptive key");
                if let Some((k, item)) = grid.remove_entry(&old) {
                    t.insert_formatted(&Key::new(new).with_leaf_decor(k.leaf_decor().clone()), item);
                }
            }
            grid.insert("adaptive", Item::Table(t));
        }
        // adaptive = false: nothing to say (its keys, if any, stay for the error)
        Some(false) => {
            grid.remove("adaptive");
        }
        None => {}
    }
    if grid.contains_key("chains_from") {
        let mut t = Table::new();
        t.decor_mut().set_prefix(if style.blank_lines { "\n" } else { "" });
        // in the file's order
        let keys: Vec<String> = grid.iter().map(|(k, _)| k.to_string()).filter(|k| ["chains_from", "chain_points", "common_points"].contains(&k.as_str())).collect();
        for old in keys {
            let new = match old.as_str() {
                "chains_from" => "from",
                "chain_points" => "points",
                _ => "common_points",
            };
            if let Some((k, item)) = grid.remove_entry(&old) {
                if old == "chains_from" {
                    carry_comments(&k, &mut t, style);
                    t.insert_formatted(&Key::new(new), item);
                } else {
                    t.insert_formatted(&Key::new(new).with_leaf_decor(k.leaf_decor().clone()), item);
                }
            }
        }
        grid.insert("chains", Item::Table(t));
    } else if let Some(v) = grid.get("chain_points").and_then(Item::as_integer).filter(|v| *v >= 0) {
        grid.remove("chain_points");
        compat.chain_points = Some(v as usize);
        notes.push(format!("[grid] chain_points = {v} without chains_from has no effect: format 3 leaves it out (it was part of the checkpoint identity, so a checkpoint of this file resumes only with the format-2 file)"));
    }
}

/// The comment lines before a removed key, moved to the header of the table that replaces it.
fn carry_comments(key: &Key, t: &mut Table, style: Style) {
    let prefix = key.leaf_decor().prefix().and_then(|p| p.as_str()).unwrap_or("");
    let blank = if style.blank_lines { "\n" } else { "" };
    t.decor_mut().set_prefix(if prefix.contains('#') { format!("{blank}{}", prefix.trim_start_matches('\n')) } else { blank.to_string() });
}

fn has_table(root: &Table, name: &str) -> bool {
    root.get(name).is_some_and(|i| i.is_table_like())
}

/// The table at `path` below `root`, if there is one.
fn table<'a>(root: &'a Table, path: &[&str]) -> Option<&'a dyn TableLike> {
    let mut t: &dyn TableLike = root;
    for p in path {
        t = t.get(p)?.as_table_like()?;
    }
    Some(t)
}

fn table_mut<'a>(root: &'a mut Table, path: &[&str]) -> Option<&'a mut dyn TableLike> {
    let mut t: &mut dyn TableLike = root;
    for p in path {
        t = t.get_mut(p)?.as_table_like_mut()?;
    }
    Some(t)
}

/// Remove `key` from the table at `path`, with its decoration (comments).
fn take(root: &mut Table, path: &[&str], key: &str) -> Option<(Key, Item)> {
    let t = table_mut(root, path)?;
    let k = t.key(key)?.clone();
    let item = t.remove(key)?;
    Some((k, item))
}

/// Where a moved key goes in its table.
#[derive(Clone, Copy, PartialEq)]
enum At {
    /// First: before the keys there (a key appended after the last would come before comment lines that continue
    /// that key's comment, which the file keeps with the next table's header).
    Front,
    /// Last.
    End,
}

/// How a new table is set off: with a blank line before its header when the file sets off its tables so.
#[derive(Clone, Copy)]
struct Style {
    blank_lines: bool,
    /// A new top-level table goes at this position (that of [evolution]: right after it).
    position: Option<usize>,
}

/// Insert `key` (with the decoration of the moved entry `e`) into the table at `path`, made where missing (a new
/// top-level table at the style's position; the tables between are implicit).
fn put(root: &mut Table, path: &[&str], key: &str, e: (Key, Item), at: At, style: Style) {
    let (old, item) = e;
    let mut t: &mut dyn TableLike = root;
    for (i, p) in path.iter().enumerate() {
        if !t.contains_key(p) {
            let mut new = Table::new();
            if i + 1 < path.len() {
                new.set_implicit(true);
            }
            if i == 0
                && let Some(pos) = style.position
            {
                new.set_position(pos);
            }
            new.decor_mut().set_prefix(if style.blank_lines { "\n" } else { "" });
            t.insert(p, Item::Table(new));
        }
        t = t.get_mut(p).and_then(Item::as_table_like_mut).expect("a table made above");
    }
    let new_key = Key::new(key).with_leaf_decor(old.leaf_decor().clone());
    // the table's entries taken out, to be put back in order around the new one (their decorations and the
    // positions of tables below are kept)
    let names: Vec<String> = t.iter().map(|(k, _)| k.to_string()).collect();
    let mut entries: Vec<(Key, Item)> = Vec::new();
    if at != At::End {
        for n in &names {
            let k = t.key(n).expect("a key listed").clone();
            let v = t.remove(n).expect("a key listed");
            entries.push((k, v));
        }
    }
    insert(t, (new_key, item));
    for e in entries {
        insert(t, e);
    }
}

fn insert(t: &mut dyn TableLike, (k, v): (Key, Item)) {
    match t.entry_format(&k) {
        toml_edit::Entry::Vacant(e) => {
            e.insert(v);
        }
        toml_edit::Entry::Occupied(mut o) => {
            o.insert(v);
        }
    }
}

/// Rename `old` to `new` in the table at `path`, in its place (the entries are taken out and put back in order).
fn rename(root: &mut Table, path: &[&str], old: &str, new: &str) {
    let Some(t) = table_mut(root, path) else { return };
    if !t.contains_key(old) || t.contains_key(new) {
        return;
    }
    let names: Vec<String> = t.iter().map(|(k, _)| k.to_string()).collect();
    let mut entries = Vec::new();
    for n in &names {
        let k = t.key(n).expect("a key listed").clone();
        let v = t.remove(n).expect("a key listed");
        entries.push(if n == old { (Key::new(new).with_leaf_decor(k.leaf_decor().clone()), v) } else { (k, v) });
    }
    for e in entries {
        insert(t, e);
    }
}

/// Set the string value of `item` (made when `Item::None`), keeping its decoration.
fn set_str(item: &mut Item, s: &str) {
    match item.as_value_mut() {
        Some(v) => {
            let decor = v.decor().clone();
            *v = s.into();
            *v.decor_mut() = decor;
        }
        None => *item = toml_edit::value(s),
    }
}

#[cfg(test)]
mod tests;
