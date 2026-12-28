//! The layers of this crate: a module may use its own layer and those below it. `layers/layers.txt` names the layers from bottom to top and the place of
//! every module, `layers/exceptions.txt` the uses that go the wrong way today; that list may only shrink.
//!
//! The test reads the sources: every `use` and every path that starts with `crate::`, `super::`, `self::` or the name of a child
//! module, followed through re-exports to the module that defines the name. Test code is left out. What it cannot see is a method called on a value whose type is
//! named nowhere in the file, and a field's type.
//!
//! The table of all uses: `cargo test -p roemer-core --test layers -- --ignored --nocapture`.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

#[derive(Clone, Debug, PartialEq)]
struct Tok<'a> {
    s: &'a str,
    line: usize,
}

/// The identifiers and signs of a source text without comments, texts and characters; `::` is one sign, `$crate` is `crate`.
fn tokens(src: &str) -> Vec<Tok<'_>> {
    let c = src.as_bytes();
    let (mut i, mut line, mut out) = (0, 1, Vec::<Tok>::new());
    let find = |from: usize, end: &str| src.get(from..).and_then(|s| s.find(end)).map_or(c.len(), |k| from + k + end.len());
    // (a letter outside ASCII is several bytes, all of them above 127)
    // (plain loops: the test must be quick without optimisation too)
    let word_end = |from: usize| {
        let mut k = from;
        while k < c.len() && matches!(c[k], b'a'..=b'z' | b'A'..=b'Z' | b'0'..=b'9' | b'_' | 128..) {
            k += 1;
        }
        k
    };
    while i < c.len() {
        if c[i] == b' ' {
            i += 1;
            continue;
        }
        let next = c.get(i + 1).copied().unwrap_or(b' ');
        // where a comment, text, character or lifetime that begins here ends
        let mut end = match (c[i], next) {
            (b'/', b'/') => src[i..].find('\n').map_or(c.len(), |k| i + k),
            (b'/', b'*') => comment_end(c, i),
            (b'"', _) => text_end(c, i),
            (b'\'', b'\\') => find(i + 3, "'"),
            (b'\'', 128..) => find(i + 1, "'"),
            (b'\'', _) if c.get(i + 2) == Some(&b'\'') => i + 3,
            (b'\'', _) => word_end(i + 1),
            _ => i,
        };
        let mut word = i;
        if end == i {
            word = word_end(if c[i] == b'$' { i + 1 } else { i });
            // the prefix of a raw text: r"", r#""#, br#""#
            if matches!(&src[i..word], "r" | "br" | "cr") {
                let hashes = c[word..].iter().take_while(|&&x| x == b'#').count();
                if c.get(word + hashes) == Some(&b'"') {
                    end = find(word + hashes + 1, &format!("\"{}", "#".repeat(hashes)));
                }
            }
        }
        if end > i {
            // `#[path = "…"]` is the one text that matters
            if c[i] == b'"' && out.len() > 1 && out[out.len() - 2].s == "path" && out[out.len() - 1].s == "=" {
                out.push(Tok { s: &src[i + 1..end - 1], line });
            }
            if c[i] == b'"' || c[i] == b'/' && next == b'*' || word > i {
                line += c[i..end].iter().filter(|&&x| x == b'\n').count();
            }
            i = end;
        } else if word > i {
            let s = &src[i..word];
            out.push(Tok { s: if s == "$crate" { "crate" } else { s }, line });
            i = word;
        } else if c[i] == b':' && next == b':' {
            out.push(Tok { s: "::", line });
            i += 2;
        } else {
            if c[i] == b'\n' {
                line += 1;
            } else if !c[i].is_ascii_whitespace() {
                out.push(Tok { s: &src[i..i + 1], line });
            }
            i += 1;
        }
    }
    out
}

/// Where the text in quotes that begins at `i` ends (one past it).
fn text_end(c: &[u8], i: usize) -> usize {
    let mut n = i + 1;
    while n < c.len() && c[n] != b'"' {
        n += if c[n] == b'\\' { 2 } else { 1 };
    }
    (n + 1).min(c.len())
}

/// Where the comment `/* … */` that begins at `i` ends; comments may lie in each other.
fn comment_end(c: &[u8], i: usize) -> usize {
    let (mut n, mut depth) = (i + 2, 1);
    while depth > 0 && n < c.len() {
        match &c[n..c.len().min(n + 2)] {
            b"*/" => (depth, n) = (depth - 1, n + 2),
            b"/*" => (depth, n) = (depth + 1, n + 2),
            _ => n += 1,
        }
    }
    n
}

/// What a module says: its children, the names it defines, what it brings in, and the paths it uses.
#[derive(Default, Debug)]
struct Module {
    file: PathBuf,
    test: bool,
    names: BTreeSet<String>,
    /// name in this module → the path it stands for, as written
    imports: BTreeMap<String, Vec<String>>,
    globs: Vec<Vec<String>>,
    /// path as written, line, in test code
    paths: Vec<(Vec<String>, usize, bool)>,
}

type Modules = BTreeMap<String, Module>;

fn join(m: &str, name: &str) -> String {
    if m.is_empty() { name.to_string() } else { format!("{m}::{name}") }
}

/// Where the item that starts at `i` ends (one past it).
fn item_end(t: &[Tok], mut i: usize) -> usize {
    while t.get(i).is_some_and(|x| x.s == "#") {
        i = closing(t, i + 1) + 1;
    }
    // (`pub(crate) use a::{b, c};` ends at its semicolon, everything else with a brace at the closing one)
    let mut first = i + usize::from(t.get(i).is_some_and(|x| x.s == "pub"));
    if first > i && t.get(first).is_some_and(|x| x.s == "(") {
        first = closing(t, first) + 1;
    }
    let import = t.get(first).is_some_and(|x| x.s == "use");
    let field = t.get(i + 1).is_some_and(|x| x.s == ":") || t.get(i + 2).is_some_and(|x| x.s == ":");
    while i < t.len() {
        match t[i].s {
            ";" => return i + 1,
            "," if field => return i + 1,
            "}" => return i,
            "{" if !import => return closing(t, i) + 1,
            "{" | "(" | "[" => i = closing(t, i) + 1,
            _ => i += 1,
        }
    }
    i
}

/// The index of the bracket that closes the one at `i`.
fn closing(t: &[Tok], i: usize) -> usize {
    let mut depth = 0;
    for (k, x) in t.iter().enumerate().skip(i) {
        match x.s {
            "{" | "(" | "[" => depth += 1,
            "}" | ")" | "]" => {
                depth -= 1;
                if depth == 0 {
                    return k;
                }
            }
            _ => {}
        }
    }
    t.len() - 1
}

/// The leaves of a `use` tree from `i`: (path, name in this module or `*`, line); returns the index after it.
fn use_tree(t: &[Tok], mut i: usize, base: &[String], out: &mut Vec<(Vec<String>, String, usize)>) -> usize {
    let mut path = base.to_vec();
    let line = t[i].line;
    loop {
        match t.get(i).map(|x| x.s) {
            Some("{") => {
                i += 1;
                while t[i].s != "}" {
                    i = use_tree(t, i, &path, out);
                    if t[i].s == "," {
                        i += 1;
                    }
                }
                return i + 1;
            }
            Some("*") => {
                out.push((path, "*".into(), line));
                return i + 1;
            }
            Some("::") => i += 1,
            Some(s) if s != "," && s != ";" && s != "}" => {
                // `self` inside braces is the path itself
                if !(s == "self" && !path.is_empty()) {
                    path.push(s.to_string());
                }
                i += 1;
                if t[i].s == "as" {
                    out.push((path, t[i + 1].s.to_string(), line));
                    return i + 2;
                }
                if t[i].s != "::" {
                    let name = path.last().unwrap().clone();
                    out.push((path, name, line));
                    return i;
                }
            }
            _ => return i,
        }
    }
}

const ITEMS: [&str; 9] = ["fn", "struct", "enum", "trait", "type", "const", "static", "union", "macro_rules"];

/// Read the module `name` whose text is `t`, in `file`; its children's files lie in `dir`.
fn read(t: &[Tok], name: &str, file: &Path, dir: &Path, test: bool, all: &mut Modules) {
    let mut m = Module { file: file.to_path_buf(), test, ..Default::default() };
    // the ends of the items that are test code
    let mut test_until = 0;
    let mut depth = 0;
    let mut i = 0;
    let mut given_file = None;
    while i < t.len() {
        let s = t[i].s;
        let here = test || i < test_until;
        let next = t.get(i + 1).map_or("", |x| x.s);
        let after = t.get(i + 2).map_or("", |x| x.s);
        if s == "#" && next == "[" {
            let e = closing(t, i + 1);
            let a: Vec<&str> = t[i + 2..e].iter().map(|x| x.s).collect();
            if a == ["test"] || (a[0] == "cfg" && !a.contains(&"not") && !a.contains(&"any") && (a.contains(&"test") || a.contains(&"doctest"))) {
                test_until = test_until.max(item_end(t, e + 1));
            }
            if a[0] == "path" {
                given_file = Some(file.with_file_name(a[2]));
            }
            i = e + 1;
        } else if s == "mod" && after == ";" && !next.starts_with('$') {
            let files = given_file.take().map_or(vec![dir.join(format!("{next}.rs")), dir.join(next).join("mod.rs")], |f| vec![f]);
            let f = files.iter().find(|f| f.exists()).unwrap_or_else(|| panic!("{}: no file for the module {next}", file.display()));
            let text = std::fs::read_to_string(f).unwrap();
            read(&tokens(&text), &join(name, next), f, &dir.join(next), here, all);
            i += 3;
        } else if s == "mod" && after == "{" {
            let e = closing(t, i + 2);
            read(&t[i + 3..e], &join(name, next), file, &dir.join(next), here, all);
            i = e + 1;
        } else if s == "use" && (i == 0 || t[i - 1].s != "::") && next != "<" {
            let mut leaves = Vec::new();
            i = use_tree(t, i + 1, &[], &mut leaves);
            for (path, as_name, line) in leaves {
                if as_name == "*" {
                    if !here || test {
                        m.globs.push(path.clone());
                    }
                } else if (!here || test) && as_name != "_" {
                    m.imports.insert(as_name, path.clone());
                }
                m.paths.push((path, line, here));
            }
        } else if next == "::" && s.starts_with(|c: char| c.is_alphabetic() || c == '_') && (i == 0 || t[i - 1].s != "::") {
            let (mut path, line) = (vec![s.to_string()], t[i].line);
            i += 1;
            while t.get(i).is_some_and(|x| x.s == "::") && t.get(i + 1).is_some_and(|x| x.s.starts_with(|c: char| c.is_alphabetic() || c == '_')) {
                path.push(t[i + 1].s.to_string());
                i += 2;
            }
            m.paths.push((path, line, here));
        } else {
            match s {
                "{" => depth += 1,
                "}" => depth -= 1,
                _ if depth == 0 && ITEMS.contains(&s) => {
                    let n = if next == "!" { after } else { next };
                    m.names.insert(n.to_string());
                }
                _ => {}
            }
            i += 1;
        }
    }
    all.insert(name.to_string(), m);
}

/// Where a path written in the module `from` starts, and what is left of it.
fn start<'a>(from: &str, path: &'a [String]) -> (String, &'a [String]) {
    match path[0].as_str() {
        "crate" => (String::new(), &path[1..]),
        "self" => (from.to_string(), &path[1..]),
        "super" => {
            let up = path.iter().take_while(|s| *s == "super").count();
            let parts: Vec<&str> = from.split("::").collect();
            (parts[..parts.len().saturating_sub(up)].join("::"), &path[up..])
        }
        _ => (from.to_string(), path),
    }
}

/// The module that a path names as it is written, re-exports not followed.
fn named(all: &Modules, from: &str, path: &[String]) -> String {
    let (mut at, rest) = start(from, path);
    for s in rest {
        if !all.contains_key(&join(&at, s)) {
            break;
        }
        at = join(&at, s);
    }
    at
}

/// `path` with its first name replaced, if that is a module brought in by a `use` (`use crate::run;`, then `run::begin::…`).
fn through_import(all: &Modules, from: &str, path: &[String]) -> Option<Vec<String>> {
    let p = all[from].imports.get(&path[0]).filter(|p| p[0] != path[0] && path.len() > 1)?;
    let (at, rest) = start(from, p);
    all.contains_key(&rest.iter().fold(at, |a, s| join(&a, s))).then(|| p.iter().chain(&path[1..]).cloned().collect())
}

/// The module that defines what `path`, written in the module `from`, stands for; None if it is no path of this crate.
fn resolve(all: &Modules, from: &str, path: &[String], depth: usize) -> Option<String> {
    if depth > 20 {
        return None;
    }
    if let Some(p) = through_import(all, from, path) {
        return resolve(all, from, &p, depth + 1);
    }
    let (mut at, mut rest) = start(from, path);
    // the name of an item brought in by a `use`: that `use` is counted, not every place that names the item
    if depth == 0 && !["crate", "self", "super"].contains(&path[0].as_str()) && !all.contains_key(&join(from, &path[0])) {
        return None;
    }
    while let Some(s) = rest.first() {
        let m = &all[&at];
        if all.contains_key(&join(&at, s)) {
            at = join(&at, s);
        } else if let Some(p) = m.imports.get(s).filter(|_| !m.names.contains(s)) {
            let mut p = p.clone();
            p.extend(rest[1..].iter().cloned());
            // a name from another crate, or one imported from itself
            return if p == path { Some(at) } else { resolve(all, &at, &p, depth + 1).or(if depth == 0 { Some(at) } else { None }) };
        } else if !m.names.contains(s) {
            let owner = m.globs.iter().filter_map(|g| resolve(all, &at, g, depth + 1)).find(|g| *g != at && defines(all, g, s, depth + 1));
            match owner {
                Some(g) => {
                    let p: Vec<String> = std::iter::once("crate").chain(g.split("::")).map(String::from).chain(rest.iter().cloned()).collect();
                    return resolve(all, &at, &p, depth + 1);
                }
                None => break,
            }
        } else {
            break;
        }
        rest = &rest[1..];
    }
    Some(at)
}

fn defines(all: &Modules, m: &str, name: &str, depth: usize) -> bool {
    let x = &all[m];
    depth < 20 && (x.names.contains(name) || x.imports.contains_key(name) || all.contains_key(&join(m, name)) || x.globs.iter().filter_map(|g| resolve(all, m, g, depth + 1)).any(|g| g != m && defines(all, &g, name, depth + 1)))
}

/// One use: the module that uses, the module that defines, and where.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Use {
    from: String,
    to: String,
    file: String,
    line: usize,
    test: bool,
}

/// All uses between the modules of the crate whose `lib.rs` lies in `src`, and the modules that are not test code.
fn uses(src: &Path) -> (Vec<Use>, BTreeSet<String>) {
    let lib = src.join("lib.rs");
    let mut all = Modules::new();
    read(&tokens(&std::fs::read_to_string(&lib).unwrap()), "", &lib, src, false, &mut all);
    let mut out = Vec::new();
    for (from, m) in &all {
        for (path, line, test) in &m.paths {
            let Some(defines) = resolve(&all, from, path, 0) else { continue };
            // the module named on the way counts too: a name taken from an upper layer that only passes it on is still taken from there
            // (the crate's root passes on `Error` and `Result` and does not count)
            let written = through_import(&all, from, path).unwrap_or_else(|| path.clone());
            for to in BTreeSet::from([named(&all, from, &written), defines]) {
                if to != *from && !to.is_empty() {
                    let file = m.file.strip_prefix(src).unwrap().to_string_lossy().replace('\\', "/");
                    out.push(Use { from: from.clone(), to, file, line: *line, test: *test });
                }
            }
        }
    }
    (out, all.into_iter().filter(|(_, m)| !m.test).map(|(n, _)| n).collect())
}

/// The layers from bottom to top, and the layer (its number) of the modules that have a line.
struct Layers {
    names: Vec<String>,
    place: BTreeMap<String, usize>,
}

impl Layers {
    fn parse(text: &str) -> Self {
        let mut l = Layers { names: Vec::new(), place: BTreeMap::new() };
        for line in lines(text) {
            if let Some(head) = line.strip_prefix('[') {
                l.names.push(head.split(']').next().unwrap().to_string());
            } else {
                assert!(l.place.insert(line.to_string(), l.names.len() - 1).is_none(), "layers.txt: {line} has two places");
            }
        }
        l
    }

    /// The layer of `module`: its own line, or that of the nearest module around it.
    fn of(&self, module: &str) -> Option<usize> {
        let mut m = module;
        loop {
            if let Some(n) = self.place.get(m) {
                return Some(*n);
            }
            m = m.rsplit_once("::")?.0;
        }
    }
}

fn lines(text: &str) -> impl Iterator<Item = &str> {
    text.lines().map(str::trim).filter(|l| !l.is_empty() && !l.starts_with('#'))
}

/// Everything that is wrong with the crate in `src`, a text for each.
fn faults(src: &Path, layers: &str, exceptions: &str, most: usize) -> Vec<String> {
    let l = Layers::parse(layers);
    let (all, modules) = uses(src);
    let mut out = Vec::new();
    for m in l.place.keys().filter(|m| !modules.contains(*m)) {
        out.push(format!("layers.txt: there is no module {m}: delete its line"));
    }
    for m in modules.iter().filter(|m| !m.is_empty() && l.of(m).is_none()) {
        out.push(format!("the module {m} has no place: add a line under its layer in solver/tests/layers/layers.txt"));
    }
    let listed: Vec<(&str, &str)> = lines(exceptions).map(|x| x.split('#').next().unwrap().split_once(" -> ").map(|(a, b)| (a.trim(), b.trim())).unwrap_or_else(|| panic!("exceptions.txt: {x}: write `module -> module`"))).collect();
    let mut wrong = BTreeSet::new();
    for u in all.iter().filter(|u| !u.test) {
        let (Some(from), Some(to)) = (l.of(&u.from), l.of(&u.to)) else { continue };
        if to <= from {
            continue;
        }
        wrong.insert((u.from.as_str(), u.to.as_str()));
        if !listed.contains(&(&u.from, &u.to)) {
            let text = format!(
                "{}:{}: {} (layer {}) uses {} (layer {}), which lies above it. Allowed from here: {}. Move the code that needs {} up, or what it needs down (docs/guide/src/design.md)",
                u.file, u.line, u.from, l.names[from], u.to, l.names[to], l.names[..=from].join(", "), u.to
            );
            if !out.contains(&text) {
                out.push(text);
            }
        }
    }
    for (n, x) in listed.iter().enumerate() {
        if listed[..n].contains(x) {
            out.push(format!("exceptions.txt: {} -> {} stands there twice", x.0, x.1));
        } else if !wrong.contains(x) {
            out.push(format!("exceptions.txt: {} -> {} occurs no longer: delete the line and lower EXCEPTIONS in solver/tests/layers.rs", x.0, x.1));
        }
    }
    if listed.len() != most {
        out.push(format!("exceptions.txt has {} lines, EXCEPTIONS in solver/tests/layers.rs is {most}. The list may only shrink", listed.len()));
    }
    out
}

/// The lines of `layers/exceptions.txt`. This number may only be lowered.
const EXCEPTIONS: usize = 20;

fn source() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("src")
}

#[test]
fn no_module_uses_a_layer_above_its_own() {
    let f = faults(&source(), include_str!("layers/layers.txt"), include_str!("layers/exceptions.txt"), EXCEPTIONS);
    assert!(f.is_empty(), "\n{}\n", f.join("\n"));
}

/// The small crate in `layers/example`: every way to write a use of an upper layer is found, at its line, and nothing else is.
#[test]
fn every_way_to_write_a_use_is_found() {
    let src = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/layers/example");
    let layers = "[low]\nlow\n[high]\nhigh\n";
    // the lines that say so themselves
    let mut expected = Vec::new();
    for file in ["low.rs", "low/inner.rs"] {
        for (n, line) in std::fs::read_to_string(src.join(file)).unwrap().lines().enumerate() {
            if let Some((_, what)) = line.split_once("// WRONG: ") {
                what.split(", ").for_each(|to| expected.push(format!("{file}:{} {to}", n + 1)));
            }
        }
    }
    let found = |f: &[String]| -> Vec<String> {
        let mut v: Vec<String> = f.iter().filter(|x| x.contains(" uses ")).map(|x| format!("{} {}", x.split(": ").next().unwrap(), x.split(" uses ").nth(1).unwrap().split(' ').next().unwrap())).collect();
        v.sort();
        v.dedup();
        v
    };
    expected.sort();
    let f = faults(&src, layers, "", 0);
    assert_eq!(found(&f), expected);
    assert_eq!(expected.len(), 12);
    assert!(f[0].contains("(layer low) uses") && f[0].contains("Allowed from here: low."), "{}", f[0]);

    // an exception covers its pair of modules and no other
    let f = faults(&src, layers, "low::inner -> high  # a reason", 1);
    assert_eq!(found(&f), expected.iter().filter(|x| !(x.starts_with("low/inner") && x.ends_with(" high"))).cloned().collect::<Vec<_>>());
    // one that does not occur, one too many, a module that is not there, a module without a place
    let f = faults(&src, "[low]\nlow\nnowhere\n", "high -> low", 0);
    for text in ["high -> low occurs no longer", "has 1 lines, EXCEPTIONS in solver/tests/layers.rs is 0", "there is no module nowhere", "the module high has no place"] {
        assert!(f.iter().any(|x| x.contains(text)), "{text}: {f:?}");
    }
}

/// How many uses there are between the modules, outside tests and in them.
#[test]
#[ignore = "a table for the reader"]
fn table_of_uses() {
    let (all, _) = uses(&source());
    let mut n: BTreeMap<(String, String), [usize; 2]> = BTreeMap::new();
    for u in &all {
        n.entry((u.from.clone(), u.to.clone())).or_default()[u.test as usize] += 1;
    }
    for ((a, b), [x, t]) in &n {
        println!("{a} {b} {x} {t}");
    }
}
