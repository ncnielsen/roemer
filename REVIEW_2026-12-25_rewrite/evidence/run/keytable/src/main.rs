//! Prototype: one table of keys as data (table.rs). From it come the reader, the checks, the "no effect" refusals, the identity of a
//! resume or a branch, the guide's tables and a JSON schema. No function below names a key.
use std::collections::{BTreeMap, BTreeSet};
use toml::Value;
mod table;
use table::{KEYS, TABLES};

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Part { State, Numerics, Observers, Machine }
pub enum Ty { Num { lo: f64, open: bool, hi: f64 }, Nums(f64), Int(i64, i64), Ints, Flag, Word(&'static [&'static str]), Text, Texts, Lists, Vec3, Table1(&'static [&'static str]), Or(&'static Ty, &'static Ty) }
/// a condition on the effective value (given or default) of another key; ".x" is a key of the same table
pub enum When { Is(&'static str, &'static [&'static str]), Not(&'static str, &'static [&'static str]), Over(&'static str, f64), Given(&'static str), Absent(&'static str), AnyGiven(&'static [&'static str]) }
pub struct Key { at: &'static str, name: &'static str, ty: Ty, def: &'static str, unit: &'static str, part: Part, when: &'static [When], doc: &'static str }
pub struct Table(&'static str, bool, &'static [When]);

fn plain(v: &Value) -> String { match v { Value::String(s) => s.clone(), v => v.to_string() } }
fn number(v: &Value) -> Option<f64> { v.as_float().or(v.as_integer().map(|i| i as f64)) }
impl Ty {
    fn words(&self) -> String {
        match self {
            Ty::Num { lo, open, hi } => format!("a number {} {lo}{}", if *open { "above" } else { "from" }, if *hi < 1e15 { format!(" to {hi}") } else { String::new() }),
            Ty::Nums(lo) => format!("numbers above {lo}"), Ty::Int(a, b) => format!("a whole number from {a} to {b}"), Ty::Ints => "whole numbers".into(), Ty::Flag => "true or false".into(),
            Ty::Word(w) => w.iter().map(|w| format!("\"{w}\"")).collect::<Vec<_>>().join(", "), Ty::Text => "text".into(), Ty::Texts => "a list of texts".into(), Ty::Lists => "a list of lists".into(),
            Ty::Vec3 => "three numbers".into(), Ty::Table1(k) => format!("a table of {}", k.join(", ")), Ty::Or(a, b) => format!("{}, or {}", a.words(), b.words()),
        }
    }
    fn takes(&self, v: &Value) -> bool {
        let list = |f: &dyn Fn(&Value) -> bool| v.as_array().is_some_and(|a| !a.is_empty() && a.iter().all(f));
        match self {
            // written so that nan is refused
            Ty::Num { lo, open, hi } => number(v).is_some_and(|x| (if *open { x > *lo } else { x >= *lo }) && x <= *hi),
            Ty::Nums(lo) => list(&|x| number(x).is_some_and(|x| x > *lo && x.is_finite())), Ty::Int(a, b) => v.as_integer().is_some_and(|i| (*a..=*b).contains(&i)), Ty::Ints => list(&|x| x.is_integer()),
            Ty::Flag => v.is_bool(), Ty::Word(w) => v.as_str().is_some_and(|s| w.contains(&s)), Ty::Text => v.is_str(), Ty::Texts => list(&|x| x.is_str()), Ty::Lists => list(&|x| x.is_array()),
            Ty::Vec3 => list(&|x| number(x).is_some_and(f64::is_finite)) && v.as_array().is_some_and(|a| a.len() == 3),
            Ty::Table1(k) => v.as_table().is_some_and(|t| t.keys().all(|n| k.contains(&n.as_str())) && t.values().all(|x| number(x).is_some_and(f64::is_finite))), Ty::Or(a, b) => a.takes(v) || b.takes(v),
        }
    }
    /// one spelling per value: `1` and `1.0` are one number
    fn canon(&self, v: &Value) -> String { match (self, number(v)) { (Ty::Num { .. }, Some(x)) => format!("{x:?}"), (Ty::Or(a, _), Some(_)) if a.takes(v) => a.canon(v), (Ty::Vec3 | Ty::Nums(_), _) => format!("{:?}", v.as_array().unwrap().iter().filter_map(number).collect::<Vec<_>>()), _ => plain(v) } }
}
fn join(t: &str, n: &str) -> String { if t.is_empty() { n.into() } else { format!("{t}.{n}") } }
/// "observe[3]" is an instance of "observe[]"
fn kind_of(path: &str) -> String { let mut o = String::new(); let mut inside = false; for c in path.chars() { if c == ']' { inside = false } if !inside { o.push(c) } if c == '[' { inside = true } } o }
fn far(a: &str, b: &str) -> usize { let b: Vec<char> = b.chars().collect(); let mut d: Vec<usize> = (0..=b.len()).collect(); for (i, c) in a.chars().enumerate() { let mut l = i; d[0] = i + 1; for j in 0..b.len() { let s = l + usize::from(c != b[j]); l = d[j + 1]; d[j + 1] = s.min(l + 1).min(d[j] + 1); } } d[b.len()] }

#[derive(Default)]
pub struct File { given: BTreeMap<String, Value>, tables: BTreeSet<String>, errors: Vec<String> }
impl File {
    fn walk(&mut self, path: &str, t: &toml::Table) {
        self.tables.insert(path.into());
        let at = kind_of(path);
        for (n, v) in t {
            let sub = join(path, n);
            match v {
                Value::Table(x) if TABLES.iter().any(|t| t.0 == kind_of(&sub)) => self.walk(&sub, x),
                Value::Array(a) if TABLES.iter().any(|t| t.0 == format!("{}[]", kind_of(&sub))) => { for (i, x) in a.iter().enumerate() { match x.as_table() { Some(x) => self.walk(&format!("{sub}[{}]", i + 1), x), None => self.errors.push(format!("{sub}: must be a table")) } } self.tables.insert(sub); }
                v => match KEYS.iter().find(|k| k.at == at && k.name == n) {
                    None => { let near = KEYS.iter().filter(|k| k.at == at).map(|k| (far(n, k.name), k.name)).min().filter(|m| m.0 <= 3); self.errors.push(format!("{sub}: unknown{}", near.map_or(String::new(), |m| format!("; did you mean {}?", m.1)))) }
                    Some(k) if !k.ty.takes(v) => self.errors.push(format!("{sub} = {}: must be {}", plain(v), k.ty.words())),
                    Some(_) => { self.given.insert(sub, v.clone()); }
                },
            }
        }
    }
    /// the value a key has: the given one, else its default; None when it does not apply
    fn value(&self, path: &str) -> Option<Value> {
        if let Some(v) = self.given.get(path) { return Some(v.clone()); }
        let (t, n) = path.rsplit_once('.').unwrap_or(("", path));
        let k = KEYS.iter().find(|k| k.at == kind_of(t) && k.name == n)?;
        if k.def.is_empty() || k.def == "!" || self.obstacle(k, t).is_some() { return None; }
        Some(k.def.strip_prefix('~').map_or_else(|| format!("x = {}", k.def).parse::<toml::Table>().unwrap()["x"].clone(), |w| Value::String(format!("<{w}>"))))
    }
    /// the first condition that keeps a key (or its table) from having an effect, in words
    fn obstacle(&self, k: &Key, table: &str) -> Option<String> {
        let t = TABLES.iter().find(|t| t.0 == k.at).unwrap();
        let full = |p: &str| if p.starts_with('.') { format!("{table}{p}") } else { p.to_string() };
        let has = |p: &str| self.given.contains_key(p) || self.tables.contains(p);
        t.2.iter().chain(k.when).find_map(|w| match w {
            When::Is(p, w) => { let v = self.value(&full(p)).map(|v| plain(&v)); (!v.as_ref().is_some_and(|v| w.contains(&v.as_str()))).then(|| format!("needs {p} = {}", w.join(" or "))) }
            When::Not(p, w) => self.value(&full(p)).is_some_and(|v| w.contains(&plain(&v).as_str())).then(|| format!("{p} = {}", w.join(" or "))),
            When::Over(p, x) => (!self.value(&full(p)).and_then(|v| number(&v)).is_some_and(|v| v > *x)).then(|| format!("needs {p} > {x}")),
            When::Given(p) => (!has(&full(p))).then(|| format!("needs {p}")), When::Absent(p) => has(&full(p)).then(|| format!("{p} is given")),
            When::AnyGiven(ps) => (!ps.iter().any(|p| has(p))).then(|| format!("needs one of {}", ps.join(", "))),
        })
    }
    fn read(text: &str) -> Self {
        let mut f = File::default();
        match text.parse::<toml::Table>() { Ok(t) => f.walk("", &t), Err(e) => { f.errors.push(e.message().into()); return f } }
        for t in TABLES.iter().filter(|t| !t.1) { f.tables.insert(t.0.into()); }
        for (p, _) in f.given.clone() {
            let (t, n) = p.rsplit_once('.').unwrap_or(("", &p));
            if let Some(why) = f.obstacle(KEYS.iter().find(|k| k.at == kind_of(t) && k.name == n).unwrap(), t) { f.errors.push(format!("{p}: has no effect here: {why}")); }
        }
        for t in f.tables.clone() { for k in KEYS.iter().filter(|k| k.at == kind_of(&t) && k.def == "!") { let p = join(&t, k.name); if !f.given.contains_key(&p) && f.obstacle(k, &t).is_none() && !f.errors.iter().any(|e| e.starts_with(&p)) { f.errors.push(format!("{p}: missing ({}: {})", k.doc, k.ty.words())); } } }
        f
    }
    /// the effective values of a part, one line each, in one spelling: what a checkpoint stores and a resume compares
    fn identity(&self, part: Part) -> BTreeMap<String, String> {
        self.tables.iter().flat_map(|t| KEYS.iter().filter(move |k| k.part == part && k.at == kind_of(t)).filter_map(move |k| { let p = join(t, k.name); self.value(&p).map(|v| (p, k.ty.canon(&v))) })).collect()
    }
    fn changed(&self, o: &File, part: Part) -> Vec<String> { let (a, b) = (self.identity(part), o.identity(part)); a.keys().chain(b.keys()).collect::<BTreeSet<_>>().into_iter().filter(|k| a.get(*k) != b.get(*k)).map(|k| format!("{k}: {} -> {}", a.get(k).map_or("none", |s| s), b.get(k).map_or("none", |s| s))).collect() }
}
fn guide() -> String { TABLES.iter().map(|t| format!("\n### [{}]\n| key | value | default | unit | |\n|---|---|---|---|---|\n{}", t.0, KEYS.iter().filter(|k| k.at == t.0).map(|k| format!("| `{}` | {} | {} | {} | {} |\n", k.name, k.ty.words(), match k.def { "!" => "must be given", "" => "none", d => d.trim_start_matches('~') }, k.unit, k.doc)).collect::<String>())).collect() }
fn schema(at: &str) -> String {
    fn ty(t: &Ty) -> String { match t { Ty::Num { lo, open, hi } => format!("\"type\":\"number\",\"{}\":{lo:?},\"maximum\":{hi:?}", if *open { "exclusiveMinimum" } else { "minimum" }), Ty::Int(a, b) => format!("\"type\":\"integer\",\"minimum\":{a},\"maximum\":{b}"), Ty::Flag => "\"type\":\"boolean\"".into(), Ty::Word(w) => format!("\"enum\":{w:?}"), Ty::Text => "\"type\":\"string\"".into(), Ty::Or(a, b) => format!("\"anyOf\":[{{{}}},{{{}}}]", ty(a), ty(b)), Ty::Table1(_) => "\"type\":\"object\"".into(), _ => "\"type\":\"array\"".into() } }
    let mut p: Vec<String> = KEYS.iter().filter(|k| k.at == at).map(|k| format!("\"{}\":{{{},\"description\":{:?}}}", k.name, ty(&k.ty), k.doc)).collect();
    for t in TABLES.iter().filter(|t| !t.0.is_empty() && t.0.rsplit_once('.').map_or("", |x| x.0) == at) { let n = t.0.rsplit('.').next().unwrap(); p.push(match n.strip_suffix("[]") { Some(n) => format!("\"{n}\":{{\"type\":\"array\",\"items\":{}}}", schema(t.0)), None => format!("\"{n}\":{}", schema(t.0)) }); }
    format!("{{\"type\":\"object\",\"additionalProperties\":false,\"properties\":{{{}}}}}", p.join(","))
}
fn four(text: &str) -> String { text.replacen("format = 3", "format = 4", 1) }
fn main() {
    let a: Vec<String> = std::env::args().collect();
    let get = |p: &String| std::fs::read_to_string(p).unwrap();
    match a[1].as_str() {
        "guide" => println!("{}", guide()),
        "schema" => println!("{}", schema("")),
        "check" => for p in &a[2..] { let f = File::read(&four(&get(p))); println!("{p}: {}", if f.errors.is_empty() { format!("good; {} keys given, {} in effect", f.given.len(), [Part::State, Part::Numerics, Part::Observers, Part::Machine].map(|q| f.identity(q).len()).iter().sum::<usize>()) } else { f.errors.join("\n    ") }) },
        "diff" => { let (x, y) = (File::read(&four(&get(&a[2]))), File::read(&four(&get(&a[3])))); let (s, n, o) = (x.changed(&y, Part::State), x.changed(&y, Part::Numerics), x.changed(&y, Part::Observers)); println!("state {s:?}\nnumerics {n:?}\nobservers {o:?}\n{}", if s.is_empty() && n.is_empty() && o.is_empty() { "resume" } else if s.is_empty() { "branch only (--from)" } else { "neither resume nor branch" }) }
        // both readers on many files: quiet unless they disagree
        "both" => { let (mut same, mut n) = (0, 0); for p in &a[2..] { let t = get(p); let old = numerical_relativity::run::runfile::parse(&t).err().map(|e| e.to_string()); let new = File::read(&four(&t)); n += 1; if old.is_none() == new.errors.is_empty() { same += 1 } else { println!("{p}: present reader {}; table {}", old.map_or("takes it".into(), |e| e.chars().take(150).collect::<String>()), new.errors.join(" | ").chars().take(230).collect::<String>()) } } println!("{same} of {n} files: the same verdict") }
        // cases LIST DIR : label, base, old, new
        "cases" => { let (mut n, mut o, mut w) = (0, 0, 0); for l in get(&a[2]).lines() { let c: Vec<&str> = l.split('\t').collect(); if c.len() < 4 { continue } let b = get(&format!("{}/{}.toml", a[3], c[1])); let u = |s: &str| s.replace("\\n", "\n"); let t = if c[2].is_empty() { format!("{b}\n{}\n", u(c[3])) } else { b.replacen(&u(c[2]), &u(c[3]), 1) }; let old = std::panic::catch_unwind(|| numerical_relativity::run::runfile::parse(&t).err().map(|e| e.to_string())).unwrap_or(Some("panic".into())); let new = File::read(&four(&t)); n += 1; o += usize::from(old.is_some()); w += usize::from(!new.errors.is_empty()); if old.is_some() == new.errors.is_empty() { println!("{:42} present: {:9} table: {}", c[0], if old.is_some() { "refused" } else { "taken" }, if new.errors.is_empty() { "taken".into() } else { new.errors.join(" | ").chars().take(150).collect::<String>() }) } } println!("{n} cases: refused before the run by the present reader {o}, by the table {w}") }
        // identity FILE... : another value for every key in effect; does the present identity see it?
        "identity" => {
            use numerical_relativity::run::checkpoint::identity::Identity;
            let of = |t: &str| std::panic::catch_unwind(|| numerical_relativity::run::runfile::parse(t).ok().and_then(|r| Identity::of(&r).ok()).map(|i| format!("{i:?}"))).ok().flatten();
            for p in &a[2..] {
                let t = get(p); let f = File::read(&four(&t)); let Some(base) = of(&t) else { println!("{p}: no identity"); continue };
                let (mut seen, mut blind, mut refused) = (0, vec![], vec![]);
                for tab in &f.tables { for k in KEYS.iter().filter(|k| k.at == kind_of(tab) && k.name != "kind" && k.name != "format") {
                    if f.obstacle(k, tab).is_some() { continue }
                    let path = join(tab, k.name); let now = f.value(&path);
                    let mut other: Vec<Value> = vec![];
                    fn alt(t: &Ty, now: &Option<Value>, o: &mut Vec<Value>) { match t { Ty::Num { lo, hi, .. } => { let x = now.as_ref().and_then(number).unwrap_or(1.0); for y in [x * 1.25, x * 0.75, x + 0.125, 0.5 * (lo + hi.min(1.0)), 0.3, 1.0] { o.push(Value::Float(y)) } } Ty::Int(..) => { let x = now.as_ref().and_then(|v| v.as_integer()).unwrap_or(1); for y in [x + 4, x + 1, x - 1, 1, 9, 13] { o.push(Value::Integer(y)) } } Ty::Flag => o.push(Value::Boolean(!now.as_ref().and_then(|v| v.as_bool()).unwrap_or(false))), Ty::Word(w) => for x in w.iter() { o.push(Value::String(x.to_string())) }, Ty::Vec3 => { let mut a = now.as_ref().and_then(|v| v.as_array().cloned()).unwrap_or(vec![Value::Float(0.0); 3]); a[0] = Value::Float(number(&a[0]).unwrap() + 0.013); o.push(Value::Array(a)) } Ty::Nums(_) => o.push(Value::Array(vec![Value::Float(1.7)])), Ty::Or(a, b) => { alt(a, now, o); alt(b, now, o) } Ty::Table1(_) => o.push("x = { r0 = 9.0, power = 3.0 }".parse::<toml::Table>().unwrap()["x"].clone()), Ty::Texts => o.push(Value::Array(vec![Value::String("alpha".into())])), _ => {} } }
                    alt(&k.ty, &now, &mut other);
                    let mut verdict = None;
                    for v in other { if !k.ty.takes(&v) || now.as_ref().is_some_and(|n| k.ty.canon(n) == k.ty.canon(&v)) { continue }
                        let mut doc: toml::Table = t.parse().unwrap(); let mut at = &mut doc;
                        for s in tab.split('.').filter(|s| !s.is_empty()) { match s.split_once('[') { None => at = at.entry(s.to_string()).or_insert(Value::Table(toml::Table::new())).as_table_mut().unwrap(), Some((n, i)) => { let i: usize = i.trim_end_matches(']').parse().unwrap(); at = at.get_mut(n).unwrap().as_array_mut().unwrap()[i - 1].as_table_mut().unwrap() } } }
                        at.insert(k.name.into(), v.clone());
                        if let Some(x) = of(&toml::to_string(&doc).unwrap()) { verdict = Some((x != base, plain(&v))); break } }
                    match verdict { None => refused.push(path), Some((true, _)) => seen += 1, Some((false, v)) if k.part != Part::Machine => blind.push(format!("{path} = {v}")), _ => {} }
                } }
                println!("{p}: {seen} keys change the identity; NOT SEEN by it: {blind:?}; no other value taken: {refused:?}");
            }
        }
        _ => panic!("?"),
    }
}
