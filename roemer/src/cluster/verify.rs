//! Verification by duplicates: the outputs of one job run on two workers, compared value by
//! value. Compared are the HDF5 output files (`*.h5`, run-file format 2: one group per series, one float64
//! dataset per column) and the CSV files (`*.csv`, `*.csv.partial`) anywhere in the two result folders, except in
//! `checkpoints/` folders. Columns that hold wall-clock times (`seconds`, `*wall*`, `*elapsed*`) are skipped.
//!
//! The rule: on one platform the software's results are computationally equivalent (identical to the last bit), so any difference there is an
//! error. Between platforms (Linux and Windows) the maths library can differ in the last bits of the initial
//! data; such differences are reported as "round-off" (not an error of the run) while every difference stays
//! below `tolerance` times the largest magnitude in its column.
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

/// One cell of a table: a number, or text (a CSV column of names).
#[derive(Clone, Debug, PartialEq)]
pub enum Cell {
    Num(f64),
    Text(String),
}

/// One series: column names and rows.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Table {
    pub columns: Vec<String>,
    pub rows: Vec<Vec<Cell>>,
}

/// The tables in one output file: an HDF5 file has one per series (its group name), a CSV file one (named "").
pub fn read_tables(path: &Path) -> Result<BTreeMap<String, Table>, String> {
    let name = path.file_name().and_then(|n| n.to_str()).unwrap_or("");
    let mut out = BTreeMap::new();
    if name.ends_with(".h5") {
        use hdf5_pure::{AttrValue, File};
        let bytes = std::fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let err = |e: hdf5_pure::Error| format!("{}: HDF5: {e}", path.display());
        let f = File::from_bytes(bytes).map_err(err)?;
        for g in f.root().groups().map_err(err)? {
            let group = f.group(&g).map_err(err)?;
            // the column order of `RunOutput` (its "columns" attribute); otherwise the datasets by name
            let columns: Vec<String> = match group.attrs().map_err(err)?.get("columns") {
                Some(AttrValue::String(s)) | Some(AttrValue::AsciiString(s)) => s.split(',').map(String::from).collect(),
                _ => group.datasets().map_err(err)?,
            };
            let data: Vec<Vec<f64>> = columns.iter().map(|c| f.dataset(&format!("{g}/{c}")).and_then(|d| d.read_f64()).map_err(err)).collect::<Result<_, _>>()?;
            let n = data.iter().map(Vec::len).max().unwrap_or(0);
            let rows = (0..n).map(|i| data.iter().map(|d| d.get(i).map_or(Cell::Text("(missing)".into()), |v| Cell::Num(*v))).collect()).collect();
            out.insert(g, Table { columns, rows });
        }
    } else {
        let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let mut lines = text.lines().filter(|l| !l.trim().is_empty());
        let columns = lines.next().map(|h| h.split(',').map(|c| c.trim().to_string()).collect()).unwrap_or_default();
        let cell = |s: &str| s.trim().parse::<f64>().map_or_else(|_| Cell::Text(s.trim().to_string()), Cell::Num);
        let rows = lines.map(|l| l.split(',').map(cell).collect()).collect();
        out.insert(String::new(), Table { columns, rows });
    }
    Ok(out)
}

/// The output files below `dir` (HDF5 and CSV, not in `checkpoints/`), by path relative to `dir`; a
/// `.csv.partial` (a testbed run that has not finished) is listed under its final name.
pub fn output_files(dir: &Path) -> BTreeMap<String, PathBuf> {
    fn walk(dir: &Path, rel: &str, out: &mut BTreeMap<String, PathBuf>) {
        let Ok(rd) = std::fs::read_dir(dir) else { return };
        for e in rd.flatten() {
            let name = e.file_name().to_string_lossy().to_string();
            let r = if rel.is_empty() { name.clone() } else { format!("{rel}/{name}") };
            let p = e.path();
            if p.is_dir() {
                if name != "checkpoints" {
                    walk(&p, &r, out);
                }
            } else if name.ends_with(".h5") || name.ends_with(".csv") {
                out.entry(r).or_insert(p);
            } else if let Some(stem) = r.strip_suffix(".partial").filter(|s| s.ends_with(".csv")) {
                out.insert(stem.to_string(), p);
            }
        }
    }
    let mut out = BTreeMap::new();
    walk(dir, "", &mut out);
    out
}

/// A column that holds a wall-clock time, which differs between any two runs.
fn is_timing(column: &str) -> bool {
    let c = column.to_ascii_lowercase();
    c == "seconds" || c.contains("wall") || c.contains("elapsed")
}

/// How to compare.
#[derive(Clone, Debug)]
pub struct Options {
    /// The second run was stopped early (a segment): compare the rows both have; missing files and series
    /// are not differences.
    pub segment: bool,
    /// Both runs on the same platform: computationally equivalent results expected.
    pub same_platform: bool,
    /// Between platforms: the largest difference allowed, relative to the largest magnitude in its column.
    pub tolerance: f64,
    /// Rows at the start of a series that the second run did not compute itself (it started from the first
    /// run's checkpoint), keyed "file series": they are skipped.
    pub seeded: BTreeMap<String, usize>,
}

impl Default for Options {
    fn default() -> Self {
        Options { segment: false, same_platform: true, tolerance: DEFAULT_TOLERANCE, seeded: BTreeMap::new() }
    }
}

/// Between platforms: differences up to 1e-9 of a column's largest magnitude count as round-off.
pub const DEFAULT_TOLERANCE: f64 = 1e-9;

/// The comparison of one series (or one CSV file).
#[derive(Clone, Debug, Default)]
pub struct Finding {
    /// "file series" (the series is empty for a CSV file)
    pub place: String,
    /// The rows compared (after the seeded ones)
    pub rows: usize,
    /// The first rows skipped (seeded)
    pub skipped: usize,
    /// Values that differ (not computationally equivalent)
    pub differing: usize,
    /// The first difference: row (counted from 1, without a CSV header), column, the two values (and t, if
    /// the series has it)
    pub first: Option<String>,
    first_row: Option<usize>,
    pub max_abs: f64,
    pub max_rel: f64,
    /// Where the largest relative difference is
    pub max_at: String,
    /// A difference in structure or text (missing series, other columns or row count): always "differs"
    pub problem: Option<String>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Verdict {
    /// Every compared value computationally equivalent.
    Identical,
    /// Between different platforms, every difference within the tolerance.
    RoundOff,
    /// A difference on the same platform, or beyond the tolerance, or in structure.
    Differs,
    /// Nothing to compare (no output yet, e.g. a segment stopped before its first output).
    Inconclusive,
}

impl Verdict {
    pub fn word(self) -> &'static str {
        match self {
            Verdict::Identical => "identical",
            Verdict::RoundOff => "round-off",
            Verdict::Differs => "differs",
            Verdict::Inconclusive => "inconclusive",
        }
    }
}

/// All findings of one comparison.
#[derive(Clone, Debug, Default)]
pub struct Report {
    pub findings: Vec<Finding>,
    /// Problems outside the files (e.g. different exit codes); each makes the verdict "differs".
    pub problems: Vec<String>,
    /// Information that does not change the verdict (files only one side has, in a segment).
    pub notes: Vec<String>,
}

fn show(c: &Cell) -> String {
    match c {
        Cell::Num(v) => format!("{v:e}"),
        Cell::Text(s) => format!("{s:?}"),
    }
}

/// Compare two tables (`a` the first run, `b` the duplicate).
pub fn compare_tables(place: &str, a: &Table, b: &Table, opts: &Options) -> Finding {
    let mut f = Finding { place: place.to_string(), ..Default::default() };
    if a.columns != b.columns {
        f.problem = Some(format!("columns differ: {:?} vs {:?}", a.columns, b.columns));
        return f;
    }
    if !opts.segment && a.rows.len() != b.rows.len() {
        f.problem = Some(format!("{} rows vs {}", a.rows.len(), b.rows.len()));
    }
    let n = a.rows.len().min(b.rows.len());
    let start = opts.seeded.get(place).copied().unwrap_or(0).min(n);
    f.skipped = start;
    f.rows = n - start;
    let t_col = a.columns.iter().position(|c| c == "t");
    let num = |c: Option<&Cell>| match c {
        Some(Cell::Num(v)) if v.is_finite() => v.abs(),
        _ => 0.0,
    };
    for (j, col) in a.columns.iter().enumerate() {
        if is_timing(col) {
            continue;
        }
        let scale = (start..n).map(|i| num(a.rows[i].get(j)).max(num(b.rows[i].get(j)))).fold(0.0, f64::max);
        for i in start..n {
            let (x, y) = (a.rows[i].get(j), b.rows[i].get(j));
            let (abs, rel) = match (x, y) {
                (Some(Cell::Num(x)), Some(Cell::Num(y))) if x.to_bits() == y.to_bits() || (x.is_nan() && y.is_nan()) => continue,
                (Some(Cell::Num(x)), Some(Cell::Num(y))) => {
                    let d = (x - y).abs();
                    (d, if scale > 0.0 && d.is_finite() { d / scale } else { f64::INFINITY })
                }
                (x, y) if x == y => continue,
                _ => {
                    f.problem.get_or_insert_with(|| format!("row {}, column {col}: {} vs {}", i + 1, x.map_or("(none)".into(), show), y.map_or("(none)".into(), show)));
                    (f64::INFINITY, f64::INFINITY)
                }
            };
            f.differing += 1;
            let at = |i: usize| match t_col.and_then(|k| a.rows[i].get(k)) {
                Some(Cell::Num(t)) => format!("row {} (t = {t}), column {col}", i + 1),
                _ => format!("row {}, column {col}", i + 1),
            };
            // the first difference in row order (columns are walked one after another)
            if f.first_row.is_none_or(|r| i < r) {
                f.first_row = Some(i);
                f.first = Some(format!("{}: {} vs {}", at(i), x.map_or("(none)".into(), show), y.map_or("(none)".into(), show)));
            }
            if rel > f.max_rel || f.max_at.is_empty() {
                f.max_rel = rel;
                f.max_at = at(i);
            }
            f.max_abs = f.max_abs.max(abs);
        }
    }
    f
}

/// Compare the outputs in two result folders (`a` the first run, `b` the duplicate).
pub fn compare_dirs(a: &Path, b: &Path, opts: &Options) -> Report {
    let mut r = Report::default();
    let (fa, fb) = (output_files(a), output_files(b));
    for (rel, pa) in &fa {
        let Some(pb) = fb.get(rel) else {
            if opts.segment {
                r.notes.push(format!("{rel}: not written by the segment"));
            } else {
                r.problems.push(format!("{rel}: missing in the duplicate"));
            }
            continue;
        };
        let (ta, tb) = match (read_tables(pa), read_tables(pb)) {
            (Ok(x), Ok(y)) => (x, y),
            (Err(e), _) | (_, Err(e)) => {
                r.problems.push(e);
                continue;
            }
        };
        for (series, x) in &ta {
            let place = format!("{rel} {series}").trim_end().to_string();
            match tb.get(series) {
                Some(y) => r.findings.push(compare_tables(&place, x, y, opts)),
                None if opts.segment => r.notes.push(format!("{place}: not written by the segment")),
                None => r.problems.push(format!("{place}: missing in the duplicate")),
            }
        }
        for series in tb.keys().filter(|s| !ta.contains_key(*s)) {
            r.problems.push(format!("{rel} {series}: only in the duplicate"));
        }
    }
    for rel in fb.keys().filter(|k| !fa.contains_key(*k)) {
        r.problems.push(format!("{rel}: only in the duplicate"));
    }
    r
}

impl Report {
    pub fn verdict(&self, opts: &Options) -> Verdict {
        if !self.problems.is_empty() || self.findings.iter().any(|f| f.problem.is_some()) {
            return Verdict::Differs;
        }
        if self.findings.iter().map(|f| f.rows).sum::<usize>() == 0 {
            return Verdict::Inconclusive;
        }
        let worst = self.findings.iter().map(|f| f.max_rel).fold(0.0, f64::max);
        if self.findings.iter().all(|f| f.differing == 0) {
            Verdict::Identical
        } else if !opts.same_platform && worst <= opts.tolerance {
            Verdict::RoundOff
        } else {
            Verdict::Differs
        }
    }

    /// One line per series and problem, for the summary file.
    pub fn lines(&self) -> Vec<String> {
        let mut v: Vec<String> = self.problems.iter().map(|p| format!("problem: {p}")).collect();
        for f in &self.findings {
            let skipped = if f.skipped > 0 { format!(" (after {} rows from the checkpoint)", f.skipped) } else { String::new() };
            let mut line = if f.differing == 0 && f.problem.is_none() {
                format!("{}: {} rows identical{skipped}", f.place, f.rows)
            } else {
                format!("{}: {} rows{skipped}, differing values: {}", f.place, f.rows, f.differing)
            };
            if let Some(p) = &f.problem {
                line += &format!("; {p}");
            }
            if let Some(first) = &f.first {
                line += &format!("; first at {first}; max |diff| {:e}, relative to the column {:e} at {}", f.max_abs, f.max_rel, f.max_at);
            }
            v.push(line);
        }
        v.extend(self.notes.iter().map(|n| format!("note: {n}")));
        v
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn table(cols: &[&str], rows: &[&[f64]]) -> Table {
        Table { columns: cols.iter().map(|c| c.to_string()).collect(), rows: rows.iter().map(|r| r.iter().map(|v| Cell::Num(*v)).collect()).collect() }
    }

    #[test]
    fn identical_tables() {
        let a = table(&["t", "x"], &[&[0.0, 1.0], &[0.5, 2.0]]);
        let f = compare_tables("s", &a, &a.clone(), &Options::default());
        assert_eq!((f.rows, f.differing, f.problem.clone()), (2, 0, None));
        let r = Report { findings: vec![f], ..Default::default() };
        assert_eq!(r.verdict(&Options::default()), Verdict::Identical);
    }

    /// The first difference is found in row order, the largest one where it is; the rule decides the verdict.
    #[test]
    fn differences_and_the_tolerance_rule() {
        let a = table(&["t", "x", "y"], &[&[0.0, 1.0, 10.0], &[0.5, 2.0, 20.0], &[1.0, 3.0, 30.0]]);
        let b = table(&["t", "x", "y"], &[&[0.0, 1.0, 10.0], &[0.5, 2.0, 20.0 * (1.0 + 1e-15)], &[1.0, 3.0 + 1e-14, 30.0]]);
        let same = Options::default();
        let f = compare_tables("run.h5 s", &a, &b, &same);
        assert_eq!(f.differing, 2);
        assert!(f.first.as_deref().unwrap().starts_with("row 2 (t = 0.5), column y"), "{:?}", f.first);
        assert!(f.max_at.starts_with("row 3 (t = 1), column x"), "{}", f.max_at);
        let r = Report { findings: vec![f], ..Default::default() };
        // the same platform: any difference is one
        assert_eq!(r.verdict(&same), Verdict::Differs);
        // between platforms: round-off up to the tolerance, beyond it a difference
        let other = Options { same_platform: false, ..Default::default() };
        assert_eq!(r.verdict(&other), Verdict::RoundOff);
        assert_eq!(r.verdict(&Options { tolerance: 1e-16, ..other }), Verdict::Differs);
    }

    /// A segment compares the rows both runs have, after the seeded ones; a full run needs all of them.
    #[test]
    fn segments_and_seeded_rows() {
        let a = table(&["t", "x"], &[&[0.0, 1.0], &[0.5, 2.0], &[1.0, 3.0]]);
        let b = table(&["t", "x"], &[&[0.0, 1.0], &[0.5, 2.0]]);
        let full = compare_tables("s", &a, &b, &Options::default());
        assert!(full.problem.as_deref().unwrap().contains("3 rows vs 2"));
        let mut seg = Options { segment: true, ..Default::default() };
        let f = compare_tables("s", &a, &b, &seg);
        assert_eq!((f.rows, f.problem), (2, None));
        seg.seeded.insert("s".into(), 2);
        let f = compare_tables("s", &a, &b, &seg);
        assert_eq!(f.rows, 0);
        assert_eq!(Report { findings: vec![f], ..Default::default() }.verdict(&seg), Verdict::Inconclusive);
    }

    /// CSV: text cells must match, timing columns are skipped.
    #[test]
    fn csv_text_and_timing_columns() {
        let dir = std::env::temp_dir().join(format!("roemer-cluster-verify-{}", std::process::id()));
        std::fs::create_dir_all(dir.join("a/checkpoints")).unwrap();
        std::fs::create_dir_all(dir.join("b")).unwrap();
        std::fs::write(dir.join("a/summary.csv"), "name,E,seconds\nr1,1.5e-3,120\n").unwrap();
        std::fs::write(dir.join("b/summary.csv"), "name,E,seconds\nr1,1.5e-3,97\n").unwrap();
        std::fs::write(dir.join("a/checkpoints/x.csv"), "ignored\n").unwrap();
        let r = compare_dirs(&dir.join("a"), &dir.join("b"), &Options::default());
        assert_eq!(r.verdict(&Options::default()), Verdict::Identical, "{:?}", r.lines());
        std::fs::write(dir.join("b/summary.csv"), "name,E,seconds\nr2,1.5e-3,97\n").unwrap();
        let r = compare_dirs(&dir.join("a"), &dir.join("b"), &Options::default());
        assert_eq!(r.verdict(&Options::default()), Verdict::Differs);
        assert!(r.lines()[0].contains("row 1, column name"), "{:?}", r.lines());
        std::fs::remove_dir_all(&dir).ok();
    }
}
