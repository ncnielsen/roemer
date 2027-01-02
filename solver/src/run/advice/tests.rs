use super::*;
use crate::run::registry::Registry;
use crate::run::runfile::{is_gh, is_run_file, is_sgb, parse, parse_in};
use std::path::{Path, PathBuf};

const ALL: [(&str, &Measured); 8] = [
    ("EDGE_LONG", &EDGE_LONG),
    ("EDGE_NEAR", &EDGE_NEAR),
    ("COUPLING_MC", &COUPLING_MC),
    ("COUPLING_WENOZ", &COUPLING_WENOZ),
    ("COUPLING_FIELD", &COUPLING_FIELD),
    ("WEAK_INSIDE", &WEAK_INSIDE),
    ("SMOOTH_STAR", &SMOOTH_STAR),
    ("NOISE", &NOISE),
];

/// The repository's folder; the published crate comes without it.
fn repository() -> Option<PathBuf> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("..");
    root.join("verification").is_dir().then_some(root)
}

/// Where the numbers of a text stand: the number in the text, the file, the beginning of its line, what comes right before it there, and the factor from there
/// to the text.
type Quote = (&'static str, &'static str, &'static str, &'static str, f64);

const EDGE: &str = "verification/outer-edge/README.md";
const HOLE: &str = "verification/outer-edge/results/hole.txt";
const FAR: &str = "verification/outer-distance/README.md";
const FAR_PLAN: &str = "verification/outer-distance/PLAN.md";
const STAR_NEW: &str = "verification/outer-edge/results/star_fourth_order.txt";
const STAR_OLD: &str = "verification/outer-edge/results/star.txt";
const BALANCE: &str = "verification/star-balance/fourth-order-metric/0.16/RESULTS.md";
const BALANCE_18: &str = "verification/star-balance/fourth-order-metric/PLAN_0.18.md";
const MAGNETISED: &str = "verification/star-balance/fourth-order-metric/runs_0.18/magnetised_mean.toml";
const CHECKS_15: &str = "verification/new-checks-0.15/README.md";
const WEIGHT: &str = "verification/dissipation-weight/README.md";

const QUOTES: &[(&str, &[Quote])] = &[
    (
        "EDGE_LONG",
        &[
            ("48", EDGE, "**H1**", "edge at ", 1.0),
            ("0.376", HOLE, "H2 cubed: run high, t = 0M: R = 2M", "lapse there ", 1.0),
            ("5.40e-5", EDGE, "| lapse where R = 2M", "| 3.84e-4 | ", 1.0),
            ("1.15e-2", EDGE, "| lapse where R = 2M", "R = 2M | ", 1.0),
            ("300", "verification/stationary-trumpet/judge.py", "    \"\"\"|mean over", "mean over ", 1.0),
            ("400", EDGE, "**H1**", "to t = ", 1.0),
            ("26", FAR_PLAN, "**`long-hole`, the same time:**", "with the edge at ", 1.0),
            ("51", FAR_PLAN, "**`long-hole`, the same time:**", "from 25.6 to ", 1.0),
        ],
    ),
    (
        "EDGE_NEAR",
        &[
            ("12", FAR, "| 12 | irreducible mass", "| ", 1.0),
            ("0.0433", FAR, "| 12 | irreducible mass", "| 0.655 % | ", 1.0),
            ("0.551", FAR, "| 12 | irreducible mass", "mass | ", 1.0),
            ("2.2", FAR_PLAN, "- **Error** E", "0 ≤ t ≤ ", 1.0),
            ("26", FAR_PLAN, "**`long-hole`, the same time:**", "with the edge at ", 1.0),
            ("8", FAR, "Mass 1 and 8 cells", "Mass 1 and ", 1.0),
        ],
    ),
    (
        "COUPLING_MC",
        &[
            ("21", "verification/star-balance/fourth-order-metric/0.16/PLAN.md", "Courant number 0.25", "outer edge at about ", 1.0),
            ("+0.50", BALANCE, "| MC | −2.0·10⁻² |", "| −2.0·10⁻² | ", 100.0),
            ("-2.0", BALANCE, "| MC | −2.0·10⁻² |", "| MC | ", 100.0),
            ("0.375", BALANCE, "## The finer run, spacing 0.375", "spacing ", 1.0),
            ("-0.99", BALANCE, "| two levels, evolving (A2) | MC | 0.75", "| −9.7·10⁻² (1.03) | ", 100.0),
            ("-9.4", BALANCE, "| two levels, evolving (A2) | MC | 0.75", "| 0.75 | ", 100.0),
            ("0.75", BALANCE, "| two levels, evolving (A2) | MC | 0.75", "| MC | ", 1.0),
            ("50", BALANCE, "Two levels, spacetime evolving, to t", "to t = ", 1.0),
            ("43", BALANCE, "- **8.** The momentum constraint", "and 9 to ", 1.0),
            ("1.11", BALANCE_18, "| C8 | 1.11 times with MC", "| C8 | ", 1.0),
            ("1.38", BALANCE_18, "| C10 | RTX 4090", "RTX 4090: **", 1.0),
            ("1.25", BALANCE_18, "| C10 | Time per step on a real card", "at most **", 1.0),
        ],
    ),
    (
        "COUPLING_WENOZ",
        &[
            ("21", EDGE, "| S1, the false rate", "12.9 (edge at ", 1.0),
            ("22", EDGE, "| S1, the false rate", "15.5 (edge at ", 1.0),
            ("-1.8", STAR_NEW, "S2, 0.75: mean change", "rate ", 1.0),
            ("-10.6", STAR_OLD, "S2, 0.75: mean change", "rate ", 1.0),
            ("-0.66", STAR_NEW, "S2, 0.5: mean change", "rate ", 1.0),
            ("-4.9", STAR_OLD, "S2, 0.5: mean change", "rate ", 1.0),
            ("25", "verification/outer-edge/judge.py", "  S2  \"mean change", "over t = ", 1.0),
            ("48", "verification/outer-edge/judge.py", "  S2  \"mean change", "= 25 to ", 1.0),
            ("+0.40", BALANCE, "| two levels, evolving (A2) | WENO-Z | 0.75", "| −9.2·10⁻² (1.04) | ", 100.0),
            ("+0.63", BALANCE, "| two levels, evolving (A2) | WENO-Z | 0.5", "| not run | ", 100.0),
            ("+0.83", BALANCE, "| WENO-Z | −1.8·10⁻² |", "| −1.8·10⁻² | ", 100.0),
            ("0.75", BALANCE, "| two levels, evolving (A2) | WENO-Z | 0.75", "| WENO-Z | ", 1.0),
            ("0.5", BALANCE, "| two levels, evolving (A2) | WENO-Z | 0.5", "| WENO-Z | ", 1.0),
            ("0.375", BALANCE, "## The finer run, spacing 0.375", "spacing ", 1.0),
            ("5.95e-4", STAR_NEW, "S5 near 0.75 rate", "H_rms ", 1.0),
            ("4.51e-4", STAR_OLD, "S5 near 0.75 rate", "H_rms ", 1.0),
            ("1.38", BALANCE_18, "| C10 | RTX 4090", "RTX 4090: **", 1.0),
            ("1.25", BALANCE_18, "| C10 | Time per step on a real card", "at most **", 1.0),
        ],
    ),
    (
        "COUPLING_FIELD",
        &[
            ("24", MAGNETISED, "points", "points = ", 0.5),
            ("3e-5", MAGNETISED, "b_max", "b_max = ", 1.0),
            ("0.5", BALANCE_18, "**On the RTX 4090, 29 December.**", "P4 at ", 1.0),
            ("0.62", BALANCE_18, "**On the RTX 4090, 29 December.**", "density falls by ", 1.0),
            ("5.4", BALANCE_18, "**On the RTX 4090, 29 December.**", "in place of ", 1.0),
            ("100", BALANCE_18, "**On the RTX 4090, 29 December.**", "to t = ", 1.0),
            ("1.67e-4", BALANCE_18, "**On the RTX 4090, 29 December.**", "again larger, ", 1e-4),
            ("0.96e-4", BALANCE_18, "**On the RTX 4090, 29 December.**", "1.67 against ", 1e-4),
            ("1.38", BALANCE_18, "| C10 | RTX 4090", "RTX 4090: **", 1.0),
            ("1.25", BALANCE_18, "| C10 | Time per step on a real card", "at most **", 1.0),
        ],
    ),
    (
        "WEAK_INSIDE",
        &[
            ("8", WEIGHT, "With the key the hole with 8 cells", "the hole with ", 1.0),
            ("0.004", WEIGHT, "With the key the hole with 8 cells", "moved by ", 1.0),
            ("100", WEIGHT, "With the key the hole with 8 cells", "in t = ", 1.0),
            ("0.18", WEIGHT, "Spinning holes at rest", "drifted by ", 1.0),
            ("10", WEIGHT, "With the key the hole with 8 cells", "the one with ", 1.0),
            ("0.5", WEIGHT, "With the key the hole with 8 cells", "10 cells and dissipation ", 1.0),
            ("0.014", WEIGHT, "With the key the hole with 8 cells", "dissipation 0.5 by ", 1.0),
            ("0.22", WEIGHT, "Spinning holes at rest", "10 cells drifted by ", 1.0),
            ("4", WEIGHT, "With 4 cells the hole still starts", "With ", 1.0),
            ("16", WEIGHT, "**4. The check that could speak", "does not.** ", 1.0),
            ("3.6", WEIGHT, "| H_rms, 1.3 ≤ r ≤ 1.9", "3.326·10⁻⁵ | ", 1.0),
        ],
    ),
    // (measured beside another code: that folder is not read here)
    ("SMOOTH_STAR", &[]),
    (
        "NOISE",
        &[
            ("10.6", CHECKS_15, "| 1′ the same without", "23 December: ", 1.0),
            ("11.9", CHECKS_15, "| 1′ the same without", "10.6 to ", 1.0),
            ("500", CHECKS_15, "| 1 noise, constraints imposed", "E(1000)/E(", 1.0),
            ("1000", CHECKS_15, "| 1 noise, constraints imposed", "E(", 1.0),
            ("2.39", CHECKS_15, "| 1 noise, constraints imposed", "from 0.77 to ", 1.0),
            ("3", CHECKS_15, "| 1 noise, constraints imposed", "2.39 (mark ", 1.0),
        ],
    ),
];

/// The number at the beginning of `s`, as the files write them: 0.18, −9.4·10⁻², 1.15e-2.
fn number(s: &str) -> f64 {
    let s = s.replace('−', "-");
    let end = |s: &str, more: &str| s.find(|c: char| !(c.is_ascii_digit() || more.contains(c))).unwrap_or(s.len());
    let mut mantissa = &s[..end(&s, "+-.e")];
    while mantissa.ends_with(['.', 'e', '-']) {
        mantissa = &mantissa[..mantissa.len() - 1];
    }
    let v: f64 = mantissa.parse().unwrap_or_else(|_| panic!("no number: {s:.40}"));
    let Some(power) = s[mantissa.len()..].strip_prefix("·10") else { return v };
    let digits: String = power.chars().map_while(|c| if c == '⁻' { Some('-') } else { "⁰¹²³⁴⁵⁶⁷⁸⁹".chars().position(|d| d == c).map(|d| (b'0' + d as u8) as char) }).collect();
    v * 10f64.powi(digits.parse().unwrap())
}

/// The numbers of a text.
fn numbers(text: &str) -> Vec<&str> {
    text.split([' ', ',', ';', ':', '(', ')']).map(|w| w.trim_end_matches('.')).filter(|w| w.trim_start_matches(['+', '-']).starts_with(|c: char| c.is_ascii_digit())).collect()
}

/// Half of the last digit of a number as it is written.
fn half_a_digit(said: &str) -> f64 {
    let (mantissa, power) = said.split_once('e').map_or((said, 0), |(m, p)| (m, p.parse().unwrap()));
    0.5 * 10f64.powi(power - mantissa.split_once('.').map_or(0, |(_, d)| d.len()) as i32)
}

/// A1: every number of every text is found in the file that it comes from, and the files are where the text says.
#[test]
fn every_number_stands_in_its_source() {
    let Some(root) = repository() else { return };
    assert_eq!(ALL.map(|a| a.0).to_vec(), QUOTES.iter().map(|q| q.0).collect::<Vec<_>>());
    for ((name, s), (_, quotes)) in ALL.iter().zip(QUOTES) {
        if s.sources.iter().any(|f| f.contains("/side-by-side/")) {
            continue;
        }
        assert!(s.sources.iter().all(|f| root.join(f).is_file()), "{name}");
        for n in numbers(s.reason) {
            assert!(quotes.iter().any(|q| q.0 == n), "{name}: {n} has no source");
        }
        for &(said, file, line, before, factor) in *quotes {
            assert!(numbers(s.reason).contains(&said), "{name}: {said} is not in the text");
            let text = std::fs::read_to_string(root.join(file)).unwrap();
            let lines: Vec<&str> = text.lines().filter(|l| l.starts_with(line)).collect();
            assert_eq!(lines.len(), 1, "{name}: {file}: {line}");
            let at = lines[0].find(before).unwrap_or_else(|| panic!("{name}: {file}: {line}: no {before:?}"));
            let found = factor * number(&lines[0][at + before.len()..]);
            // (1.036 times as large is 3.6 % larger)
            let found = if said == "3.6" { 100.0 * (found - 1.0) } else { found };
            // (49 points with a spacing of 1 reach to 24)
            let found = if line == "points" { found - factor } else { found };
            let v: f64 = said.parse().unwrap();
            assert!((v - found).abs() <= half_a_digit(said) * (1.0 + 1e-6), "{name}: {said}, but {file} has {found}");
        }
    }
}

/// `root` with `value` put at the place of `table` and `key`.
fn with(root: &toml::Table, table: &str, key: &str, value: &str) -> String {
    let mut root = root.clone();
    let mut t = &mut root;
    for p in table.split('.') {
        t = t.entry(p).or_insert_with(|| toml::Value::Table(Default::default())).as_table_mut().unwrap();
    }
    t.insert(key.into(), format!("v = {value}").parse::<toml::Table>().unwrap()["v"].clone());
    toml::to_string(&root).unwrap()
}

fn run_files(folder: &Path, found: &mut Vec<PathBuf>) {
    for path in std::fs::read_dir(folder).unwrap().map(|e| e.unwrap().path()) {
        // (what was made beside other codes is not read here)
        if path.is_dir() && path.file_name().is_some_and(|n| n != "side-by-side") {
            run_files(&path, found);
        } else if path.extension().is_some_and(|e| e == "toml") {
            found.push(path);
        }
    }
}

/// A2 and A3 over every run file of the repository: with the suggested line the file is read and the suggestion is gone; an option that is named
/// without advice can be used; and what is said of each file is the stored text, one line each. After a change of the rules write it anew with ADVICE_WRITE=1 and read the
/// difference.
#[test]
fn the_repositorys_run_files() {
    let Some(root) = repository() else { return };
    let mut files = Vec::new();
    for folder in ["verification", "benchmarks", "research", "solver/src/run/runfile/every_key"] {
        run_files(&root.join(folder), &mut files);
    }
    files.sort();
    let mut all = String::new();
    for path in &files {
        let text = std::fs::read_to_string(path).unwrap();
        if !is_run_file(&text) || is_gh(&text) || is_sgb(&text) {
            continue;
        }
        let name = path.strip_prefix(&root).unwrap().display().to_string();
        let read = |text: &str| parse_in(text, path.parent().unwrap(), Registry::builtin());
        // (files of an extension, which only its program reads)
        let Ok(rf) = read(&text) else {
            assert!(text.contains("stationary_trumpet"), "{name}");
            continue;
        };
        let table: toml::Table = text.parse().unwrap();
        for s in rf.suggestions() {
            let mut changed = table.clone();
            for o in &s.settings {
                changed = with(&changed, o.table, o.key, &o.value).parse().unwrap();
            }
            let after = read(&toml::to_string(&changed).unwrap()).unwrap_or_else(|e| panic!("{name}: {}: {e}", s.setting()));
            assert!(after.suggestions().iter().all(|n| n.settings[0].key != s.settings[0].key), "{name}: {}", s.setting());
        }
        for (r, f) in findings(&rf) {
            if f.is_none() {
                read(&with(&table, r.table, r.key, r.trial)).unwrap_or_else(|e| panic!("{name}: [{}] {} = {}: {e}", r.table, r.key, r.trial));
            }
        }
        let said: Vec<String> = rf.suggestions().iter().map(|s| format!("{} ({})", s.setting(), ALL.iter().find(|a| s.reason.starts_with(a.1.reason)).unwrap().0)).collect();
        all += &format!("{name}: {}; no advice on: {}\n", if said.is_empty() { "no suggestion".into() } else { said.join(", ") }, rf.options_without_advice().join(", "));
    }
    let stored = root.join("solver/src/run/advice/repository.txt");
    if std::env::var_os("ADVICE_WRITE").is_some() {
        std::fs::write(&stored, &all).unwrap();
    }
    let stored = std::fs::read_to_string(stored).unwrap();
    for (now, before) in all.lines().zip(stored.lines()) {
        assert_eq!(now, before);
    }
    assert_eq!(all.lines().count(), stored.lines().count());
}

fn hole(mass: f64, spin: f64, spacing: f64, points: usize, levels: usize, t_end: f64, more: &str) -> RunFile {
    let text = format!(
        "format = 4\ndefaults = \"0.17\"\nsystem = \"vacuum\"\n[grid]\nspacing = {spacing:?}\npoints = {points}\nlevels = {levels}\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nbare_mass = {mass:?}\nposition = [0.01, 0.01, 0.01]\nspin = [0.0, 0.0, {spin:?}]\n[gauge]\ninitial = \"pre_collapsed\"\neta = 1.0\n[evolution]\nt_end = {t_end:?}\n{more}\n"
    );
    parse(&if text.contains("kappa1") { text.clone() } else { format!("{text}[evolution.damping]\nkappa1 = 0.02\n") }).unwrap_or_else(|e| panic!("{e}\n{text}"))
}

fn star(levels: usize, spacing: f64, points: usize, rho_c: f64, t_end: f64, fluid: &str, more: &str) -> RunFile {
    let text = format!(
        "format = 4\ndefaults = \"0.17\"\nsystem = \"fluid\"\n[grid]\nspacing = {spacing:?}\npoints = {points}\nlevels = {levels}\n[initial_data]\nkind = \"tov\"\nk = 100.0\nrho_c = {rho_c:?}\n[gauge]\neta = 1.0\n[evolution]\nt_end = {t_end:?}\n[evolution.damping]\nkappa1 = 0.02\n[fluid]\n{fluid}\n[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n[fluid.atmosphere]\nrho_atm = 1e-10\n{more}"
    );
    parse(&text).unwrap_or_else(|e| panic!("{e}\n{text}"))
}

/// The suggestions of `rf` by the names of [`ALL`].
fn names(rf: &RunFile) -> Vec<&'static str> {
    rf.suggestions().iter().map(|s| ALL.iter().find(|a| s.reason.starts_with(a.1.reason)).unwrap().0).collect()
}

fn open(rf: &RunFile, key: &str) -> bool {
    rf.options_without_advice().iter().any(|o| o.ends_with(&format!(" {key}")))
}

#[test]
fn the_edge_of_a_hole_at_rest() {
    // the two measured runs, and the same with every length twice as large
    assert_eq!(names(&hole(1.0, 0.0, 1.5, 65, 6, 400.0, "")), ["EDGE_LONG"]);
    assert_eq!(names(&hole(2.0, 0.0, 3.0, 65, 6, 800.0, "")), ["EDGE_LONG"]);
    assert_eq!(names(&hole(1.0, 0.0, 1.0, 25, 4, 26.0, "")), ["EDGE_NEAR"]);
    // too long for an edge at 12, between 12 and 26, and over before the edge is felt
    for rf in [hole(1.0, 0.0, 1.0, 25, 4, 60.0, ""), hole(1.0, 0.0, 1.5, 25, 4, 30.0, ""), hole(1.0, 0.0, 1.0, 25, 4, 6.0, "")] {
        assert!(names(&rf).is_empty() && open(&rf, "fall_off"));
    }
    // edge at 25.6, 51.2 and 102.4, and at 48 in a short run: the horizon's mass gained almost nothing
    for (spacing, levels, t_end) in [(0.8, 4, 54.4), (1.6, 5, 112.0), (3.2, 6, 224.0), (1.5, 6, 100.0)] {
        let rf = hole(1.0, 0.0, spacing, 65, levels, t_end, "");
        assert!(names(&rf).is_empty() && open(&rf, "fall_off"), "{spacing}");
    }
    // a spin: without a clear gain
    let spins = hole(1.0, 0.5, 1.5, 65, 6, 400.0, "");
    assert!(names(&spins).is_empty() && open(&spins, "fall_off"));
}

/// A value that the file gives is not argued with, also where it is the default.
#[test]
fn a_key_that_is_set_is_left_alone() {
    for boundary in ["fall_off = 1.0", "fall_off = 2.0", "kind = \"sommerfeld\""] {
        let rf = hole(1.0, 0.0, 1.5, 65, 6, 400.0, &format!("[boundary]\n{boundary}"));
        assert!(names(&rf).is_empty() && !open(&rf, "fall_off"), "{boundary}");
    }
    assert_eq!(names(&hole(1.0, 0.0, 1.5, 65, 6, 400.0, "[boundary]\nkind = \"interior_rate\"")), ["EDGE_LONG"]);
    assert!(names(&hole(1.0, 0.5, 2.0, 49, 5, 100.0, "dissipation_weight = \"one\"")).is_empty());
}

/// Another formulation or an option that the measured runs did not have is another kind of run.
#[test]
fn other_numerics_are_not_what_was_measured() {
    let usual = hole(1.0, 0.0, 1.5, 65, 6, 400.0, "");
    let changes: [fn(&mut RunFile); 4] = [
        |rf| rf.gauge.params.formulation = Formulation::Ccz4,
        |rf| rf.gauge.params.impose_algebraic_constraints = true,
        |rf| rf.gauge.params.damping.divide_by_lapse = true,
        |rf| rf.gauge.params.gauge.shift = Shift::Frozen,
    ];
    for change in changes {
        let mut rf = usual.clone();
        change(&mut rf);
        assert!(names(&rf).is_empty() && open(&rf, "fall_off"));
    }
}

#[test]
fn a_hole_with_few_cells() {
    // 8 cells with 0.1, 10 cells with 0.5
    assert_eq!(names(&hole(1.0, 0.55, 2.0, 49, 5, 100.0, "")), ["WEAK_INSIDE"]);
    assert_eq!(names(&hole(1.0, 0.55, 1.6, 49, 5, 100.0, "dissipation = 0.5")), ["WEAK_INSIDE"]);
    // 10 cells with 0.1, 16 cells with 0.1 and with 0.5, 4 cells, without a spin
    for rf in [
        hole(1.0, 0.55, 1.6, 49, 5, 100.0, ""),
        hole(1.0, 0.55, 2.0, 49, 6, 40.0, ""),
        hole(1.0, 0.55, 2.0, 49, 6, 40.0, "dissipation = 0.5"),
        hole(1.0, 0.55, 2.0, 49, 4, 100.0, ""),
        hole(1.0, 0.0, 2.0, 49, 5, 100.0, ""),
    ] {
        assert!(names(&rf).is_empty() && open(&rf, "dissipation_weight"));
    }
}

#[test]
fn a_star_at_rest() {
    // edge at 24 and 21, finest spacing 1 and 0.75
    let sommerfeld = "[boundary]\nkind = \"sommerfeld\"\n";
    assert_eq!(names(&star(2, 2.0, 25, 1.28e-3, 52.0, "", sommerfeld)), ["COUPLING_MC"]);
    // with "mc" and the default edge the option was not run
    let mc = star(2, 2.0, 25, 1.28e-3, 52.0, "", "");
    assert!(names(&mc).is_empty() && open(&mc, "coupling"));
    // shorter than the times that were averaged
    assert!(names(&star(2, 1.5, 29, 1.28e-3, 20.0, "reconstruction = \"wenoz\"", "")).is_empty());
    assert_eq!(names(&star(2, 1.5, 29, 1.28e-3, 50.0, "reconstruction = \"wenoz\"", "")), ["COUPLING_WENOZ"]);
    let field = "[fluid.magnetic]\nb_max = 3e-5\n";
    assert_eq!(names(&star(2, 1.0, 49, 1.28e-3, 100.0, "reconstruction = \"wenoz\"", field)), ["COUPLING_FIELD"]);
    // a stronger field, one given by another key, and an edge nearer than in the runs
    for field in ["[fluid.magnetic]\nb_max = 1e-4\n", "[fluid.magnetic]\na_b = 1.0\n"] {
        assert!(names(&star(2, 1.0, 49, 1.28e-3, 100.0, "reconstruction = \"wenoz\"", field)).is_empty());
    }
    assert!(names(&star(2, 1.5, 25, 1.28e-3, 50.0, "reconstruction = \"wenoz\"", "")).is_empty());
    // a finer grid than the measured ones, a longer run, MC with a magnetic field, another reconstruction
    assert_eq!(names(&star(2, 0.5, 97, 1.28e-3, 50.0, "", sommerfeld)), Vec::<&str>::new());
    assert_eq!(names(&star(2, 2.0, 25, 1.28e-3, 104.0, "", sommerfeld)), Vec::<&str>::new());
    let mc = star(2, 1.0, 49, 1.28e-3, 100.0, "", field);
    assert!(names(&mc).is_empty() && open(&mc, "coupling"));
    assert_eq!(names(&star(2, 2.0, 25, 1.28e-3, 52.0, "reconstruction = \"ppm\"", "")), Vec::<&str>::new());
    // a star near the heaviest, and the key set
    assert!(names(&star(2, 2.0, 25, 3.0e-3, 52.0, "", sommerfeld)).is_empty());
    assert_eq!(names(&star(2, 2.0, 25, 1.28e-3, 52.0, "coupling = \"fourth_order\"", sommerfeld)), Vec::<&str>::new());
    // on one level the fluid lies on the points, where the option is refused
    let one = star(1, 1.0, 33, 1.28e-3, 50.0, "", "");
    assert!(names(&one).is_empty() && !open(&one, "coupling"));
}

/// What `roemer check` prints, and that no line looks like the progress of a run.
#[test]
fn the_lines() {
    let said = lines(&hole(1.0, 0.0, 1.0, 25, 4, 26.0, ""));
    assert_eq!(said[1], "  [boundary] fall_off = 3.0");
    assert!(said[2].ends_with(" and https://github.com/ncnielsen/roemer/blob/main/verification/outer-distance/results/rule_long-hole.json"), "{}", said[2]);
    assert!(said[3].starts_with("  roemer check has no advice on [evolution] dissipation_weight, "), "{}", said[3]);
    assert_eq!(said.len(), 4);
    assert!(lines(&hole(1.0, 0.0, 1.0, 25, 4, 6.0, ""))[0].starts_with("no suggestions for this run"));
    for s in ALL.map(|(_, m)| m.suggestion()) {
        assert!(!s.said().contains("t = ") && !s.said().contains('\n') && !s.reason.contains("  "), "{s}");
        // (short: the gain, its price, and the limit of the measurement)
        assert!(s.reason.ends_with('.') && s.reason.matches(". ").count() <= 2, "{s}");
    }
}

/// The reconstruction and the atmosphere, suggested as one.
#[test]
fn a_star_at_rest_for_a_long_time() {
    let of = |spacing: f64, points: usize, rho_c: f64, t_end: f64, fluid: &str, more: &str| star(1, spacing, points, rho_c, t_end, fluid, more);
    let usual = of(0.375, 129, 1.28e-3, 1000.0, "", "");
    assert_eq!(names(&usual), ["SMOOTH_STAR"]);
    let setting = usual.suggestions()[0].setting();
    assert_eq!(setting, "[fluid] reconstruction = \"wenoz\" and [fluid.atmosphere] rho_atm = 1e-13 and [fluid.atmosphere] threshold = 1.0");
    assert_eq!(lines(&usual)[1], format!("  {setting}, together"));
    assert!(!open(&usual, "reconstruction"));
    // another central density within the range takes another atmosphere
    let denser = of(0.375, 161, 2.0e-3, 1000.0, "", "");
    assert_eq!(names(&denser), ["SMOOTH_STAR"]);
    assert_eq!(denser.suggestions()[0].settings[1].value, "1.6e-13");
    // the way out of a stop is scaled as well
    assert!(usual.suggestions()[0].reason.contains("reset_below = 1e-6 and cold_below = 1e-4 too"));
    assert!(denser.suggestions()[0].reason.contains("reset_below = 1.6e-6 and cold_below = 1.6e-4 too"));
    for (why, rf) in [
        ("a short run", of(0.375, 129, 1.28e-3, 300.0, "", "")),
        ("longer than twice the measured time", of(0.375, 129, 1.28e-3, 2100.0, "", "")),
        ("coarse", of(1.0, 65, 1.28e-3, 1000.0, "", "")),
        ("fine", of(0.175, 289, 1.28e-3, 1000.0, "", "")),
        ("a near edge", of(0.375, 121, 1.28e-3, 1000.0, "", "")),
        ("near the heaviest star", of(0.375, 129, 3.0e-3, 1000.0, "", "")),
        ("on refined boxes", star(3, 1.5, 33, 1.28e-3, 1000.0, "", "")),
        ("another Riemann solver", of(0.375, 129, 1.28e-3, 1000.0, "riemann = \"hllc\"", "")),
        ("the limiter", of(0.375, 129, 1.28e-3, 1000.0, "positivity = true", "")),
        ("its own reconstruction", of(0.375, 129, 1.28e-3, 1000.0, "reconstruction = \"mc\"", "")),
        ("WENO-Z already, which has a warning", of(0.375, 129, 1.28e-3, 1000.0, "reconstruction = \"wenoz\"", "")),
        ("its own threshold", of(0.375, 129, 1.28e-3, 1000.0, "", "threshold = 10.0\n")),
        ("a profile", of(0.375, 129, 1.28e-3, 1000.0, "", "profile = { r0 = 20.0, power = 3 }\n")),
        ("a magnetic field", of(0.375, 129, 1.28e-3, 1000.0, "", "[fluid.magnetic]\nb_max = 3e-5\n")),
    ] {
        assert!(!names(&rf).contains(&"SMOOTH_STAR"), "{why}");
    }
    let changes: [fn(&mut RunFile); 4] = [
        |rf| rf.evolution.coupling = crate::hydro::fluid_cells::Coupling::FourthOrder,
        |rf| rf.evolution.cowling = true,
        |rf| rf.gauge.params.formulation = Formulation::Ccz4,
        |rf| {
            let InitialDataSpec::Tov { pressure_factor, .. } = &mut rf.initial_data else { unreachable!() };
            *pressure_factor = 0.9;
        },
    ];
    for change in changes {
        let mut rf = usual.clone();
        change(&mut rf);
        assert!(names(&rf).is_empty());
    }
    // the thin atmosphere alone is completed by the reconstruction
    let mut thin = of(0.375, 129, 1.28e-3, 1000.0, "", "threshold = 1.0\n");
    let InitialDataSpec::Tov { rho_atm, .. } = &mut thin.initial_data else { unreachable!() };
    *rho_atm = 1e-13;
    assert_eq!(names(&thin), ["SMOOTH_STAR"]);
}

/// A long periodic run in harmonic slicing without damping, as the noise test is.
#[test]
fn a_long_run_without_damping() {
    let of = |gauge: &str, evolution: &str, kappa1: &str, kind: &str| {
        let text = format!(
            "format = 4\ndefaults = \"0.17\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.02\npoints = 50\n[boundary]\nkind = {kind:?}\n[initial_data]\nkind = \"flat\"\n[gauge]\n{gauge}\n[evolution]\n{evolution}\n[evolution.damping]\nkappa1 = {kappa1}\n"
        );
        parse(&text).unwrap_or_else(|e| panic!("{e}\n{text}"))
    };
    let (gauge, evolution) = ("lapse = \"harmonic\"\nshift = \"frozen\"", "t_end = 1000.0\ndissipation = 0.0");
    for formulation in ["", "\nformulation = \"ccz4\""] {
        let rf = of(gauge, &format!("{evolution}{formulation}"), "0.0", "periodic");
        assert_eq!(names(&rf), ["NOISE"]);
        assert!(!open(&rf, "impose_algebraic_constraints"));
    }
    for rf in [
        of(gauge, evolution, "0.02", "periodic"),
        of(gauge, evolution, "0.0", "interior_rate"),
        of(gauge, "t_end = 100.0\ndissipation = 0.0", "0.0", "periodic"),
        of(gauge, "t_end = 1000.0\ndissipation = 0.1", "0.0", "periodic"),
        of("lapse = \"harmonic\"\nshift = \"harmonic\"", evolution, "0.0", "periodic"),
        of("lapse = \"1+log\"\nshift = \"frozen\"", evolution, "0.0", "periodic"),
    ] {
        assert!(names(&rf).is_empty() && open(&rf, "impose_algebraic_constraints"));
    }
    let set = of(gauge, &format!("{evolution}\nimpose_algebraic_constraints = false"), "0.0", "periodic");
    assert!(names(&set).is_empty() && !open(&set, "impose_algebraic_constraints"));
    // a spinning hole with damping
    assert!(!names(&hole(1.0, 0.9, 1.5, 65, 6, 400.0, "")).contains(&"NOISE"));
}
