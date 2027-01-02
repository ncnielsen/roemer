//! No parallel iterator adds floating-point numbers: rayon's `sum`, `reduce` and `fold` add in an order that depends on which
//! thread was free, so the last bits of the result do too. This test reads the sources of the repository for such calls. Add the
//! terms of each plane in parallel, `collect` the partial sums (they keep the order of the planes) and add those one after another.
//! What is exact in any order (largest, smallest, counts) is in the short list below. The test sees a call in the chain of the
//! iterator itself, and a function that takes or returns a `ParallelIterator`; an iterator that is given a name first and summed later
//! escapes it. `thread_counts.rs` compares the results.

use std::path::Path;

/// File, the call as it is written there (without spaces), and why its order does not matter.
const ALLOWED: [(&str, &str, &str); 5] = [
    ("solver/src/initial_data/xcts.rs", ".reduce(||0.0,f64::max)", "largest"),
    ("gpu/src/multi/stage.rs", ".sum::<usize>()", "a count"),
    ("solver/src/mesh/step/matter/tests.rs", ".reduce(||[0,0],|a,b|[a[0]+b[0],a[1]+b[1]])", "two counts"),
    ("solver/src/spacetime/gh/grid.rs", ".reduce(||0.0,f64::max)", "largest"),
    ("solver/src/spacetime/gh/grid.rs", ".reduce_with(|a,b|(a.0.min(b.0),a.1+b.1))", "the first point's number, and a count"),
];

/// The source with comments, strings and characters blanked, so that the brackets left are those of the code.
fn code_only(text: &str) -> String {
    let c: Vec<char> = text.chars().collect();
    let (mut out, mut i) = (String::with_capacity(text.len()), 0);
    let starts = |i: usize, s: &str| s.chars().enumerate().all(|(k, x)| c.get(i + k) == Some(&x));
    while i < c.len() {
        let from = i;
        if starts(i, "//") {
            while i < c.len() && c[i] != '\n' {
                i += 1;
            }
        } else if starts(i, "/*") {
            while i < c.len() && !starts(i, "*/") {
                i += 1;
            }
            i = (i + 2).min(c.len());
        } else if c[i] == 'r' && (i == 0 || !(c[i - 1].is_alphanumeric() || c[i - 1] == '_')) && (starts(i, "r\"") || starts(i, "r#\"")) {
            let end = if starts(i, "r\"") { "\"" } else { "\"#" };
            i += 1 + end.len();
            while i < c.len() && !starts(i, end) {
                i += 1;
            }
            i = (i + end.len()).min(c.len());
        } else if c[i] == '"' {
            i += 1;
            while i < c.len() && c[i] != '"' {
                i += if c[i] == '\\' { 2 } else { 1 };
            }
            i = (i + 1).min(c.len());
        } else if c[i] == '\'' && (starts(i + 2, "'") || c.get(i + 1) == Some(&'\\')) {
            i += if c[i + 1] == '\\' { 4 } else { 3 };
            while i < c.len() && c[i - 1] != '\'' {
                i += 1;
            }
        } else {
            out.push(c[i]);
            i += 1;
            continue;
        }
        out.extend(c[from..i].iter().map(|&x| if x == '\n' { '\n' } else { ' ' }));
    }
    out
}

/// The calls in `text` that add up a parallel iterator (line and call without spaces), and the functions that hand one on, whose
/// callers this search cannot follow.
fn parallel_sums(text: &str) -> Vec<(usize, String)> {
    let code = code_only(text);
    let b = code.as_bytes();
    let name = |i: usize| code[i..].split(|x: char| !(x.is_ascii_alphanumeric() || x == '_')).next().unwrap();
    let mut found = Vec::new();
    for (i, l) in code.lines().enumerate().filter(|(_, l)| l.contains("ParallelIterator") && !l.trim_start().starts_with("use ")) {
        found.push((i + 1, l.chars().filter(|x| !x.is_whitespace()).collect()));
    }
    for (start, _) in code.match_indices("par_") {
        let word_starts = start == 0 || !(b[start - 1].is_ascii_alphanumeric() || b[start - 1] == b'_') || code[..start].ends_with("into_");
        if !word_starts || !["par_iter", "par_chunk", "par_rchunk", "par_bridge", "par_window", "par_split", "par_drain"].iter().any(|p| code[start..].starts_with(p)) {
            continue;
        }
        let (mut depth, mut i) = (0, start);
        while i < b.len() {
            match b[i] {
                b'(' | b'[' | b'{' => depth += 1,
                b')' | b']' | b'}' if depth == 0 => break,
                b')' | b']' | b'}' => depth -= 1,
                b';' if depth == 0 => break,
                b'.' if depth == 0 => {
                    // up to here `rest` is a method; `collect` ends the parallel part
                    let after = i + 1 + code[i + 1..].len() - code[i + 1..].trim_start().len();
                    match name(after) {
                        "collect" | "collect_into_vec" | "for_each" => break,
                        "sum" | "product" | "reduce" | "reduce_with" | "fold" | "fold_with" | "fold_chunks" | "fold_chunks_with" | "try_reduce" | "try_reduce_with" | "try_fold" | "try_fold_with" => {
                            let open = after + code[after..].find('(').unwrap();
                            let (mut d, mut end) = (0, open);
                            loop {
                                match b[end] {
                                    b'(' => d += 1,
                                    b')' => d -= 1,
                                    _ => {}
                                }
                                end += 1;
                                if d == 0 {
                                    break;
                                }
                            }
                            let call = code[i..end].chars().filter(|x| !x.is_whitespace()).collect();
                            found.push((code[..i].matches('\n').count() + 1, call));
                            break;
                        }
                        _ => {}
                    }
                }
                _ => {}
            }
            i += 1;
        }
    }
    found
}

fn rust_files(dir: &Path, out: &mut Vec<std::path::PathBuf>) {
    for p in std::fs::read_dir(dir).unwrap().map(|f| f.unwrap().path()) {
        if p.is_dir() && p.file_name().is_some_and(|n| n != "target" && !n.to_string_lossy().starts_with('.')) {
            rust_files(&p, out);
        } else if p.extension().is_some_and(|e| e == "rs") {
            out.push(p);
        }
    }
}

#[test]
fn no_parallel_sums_of_floating_point_numbers() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).parent().unwrap();
    let mut files = Vec::new();
    for d in ["solver", "gpu", "roemer", "python", "research"] {
        rust_files(&root.join(d), &mut files);
    }
    files.sort();
    let (mut wrong, mut used) = (Vec::new(), [false; ALLOWED.len()]);
    for f in &files {
        let rel = f.strip_prefix(root).unwrap().to_string_lossy().replace('\\', "/");
        for (line, call) in parallel_sums(&std::fs::read_to_string(f).unwrap()) {
            match ALLOWED.iter().position(|a| a.0 == rel && a.1 == call) {
                Some(k) => used[k] = true,
                None => wrong.push(format!("{rel}:{line}: {call}")),
            }
        }
    }
    println!("{} files read", files.len());
    assert!(wrong.is_empty(), "the order of these depends on the threads (what to do: the head of {}):\n{}", file!(), wrong.join("\n"));
    for (a, u) in ALLOWED.iter().zip(used) {
        assert!(u, "no longer in the sources, remove it from the list: {a:?}");
    }
}

/// The search finds what it is for, and leaves alone what is added in order.
#[test]
fn the_search_finds_parallel_sums() {
    let finds = |s: &str| parallel_sums(s).into_iter().map(|(l, c)| format!("{l} {c}")).collect::<Vec<_>>();
    assert_eq!(finds("let s: f64 = v\n    .par_iter()\n    .map(|x| { let y = \")\"; x * x })\n    .sum::<f64>();"), ["4 .sum::<f64>()"]);
    assert_eq!(finds("(0..n).into_par_iter().map(f).reduce(|| 0.0, |a, b| a + b)"), ["1 .reduce(||0.0,|a,b|a+b)"]);
    assert_eq!(finds("fn f() -> f64 { v.par_chunks(4).zip(w.par_chunks(4)).map(g).fold(|| 0.0, h).sum() }"), ["1 .fold(||0.0,h)"]);
    // characters that are quotes or brackets hide nothing after them
    assert_eq!(finds(r#"let q = ['"', '\'', '\\', '(', '\u{1F}']; v.par_iter().sum::<f64>()"#), ["1 .sum::<f64>()"]);
    assert_eq!(finds("fn f(&self) -> impl ParallelIterator<Item = f64> { self.v.par_iter().copied() }").len(), 1);
    for right in ["v.par_iter().map(|x| x.iter().sum::<f64>()).collect::<Vec<_>>().iter().sum::<f64>()", "v.iter().sum::<f64>()", "// v.par_iter().sum()", "v.par_iter().for_each(f); w.iter().sum::<f64>()"] {
        assert_eq!(finds(right), Vec::<String>::new(), "{right}");
    }
}
