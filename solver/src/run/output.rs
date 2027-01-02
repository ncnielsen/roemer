//! Run output as one HDF5 file.
//!
//! A run collects named time series (one per observer: a list of columns, one row per sample)
//! and attributes (code version, git commit, the run file). [`RunOutput::write`] writes them
//! atomically (temporary file, then rename) as
//!
//! ```text
//! /                      attributes: every `set_attr` value (strings), and `output_format` (integer, [`OUTPUT_FORMAT`])
//! /<series>/             attribute "columns": the column names in order
//! /<series>/<column>     1-D float64 dataset, one value per row
//! ```
//!
//! The file is written with the pure-Rust `hdf5-pure` crate (no C library) and read by any HDF5
//! reader (h5py, the C library). Rewriting the whole file is cheap for time series; call
//! `write` at checkpoints and at the end.
use std::collections::BTreeMap;
use std::path::Path;

/// The format of the HDF5 files the program writes: the root attribute `output_format` of a run's output, of each
/// file of a `fields` observer and of a failure snapshot. It grows when a reader of the present one would
/// misunderstand a file; new attributes, series and columns do not change it. Files of before 0.15 have none and read
/// as 1.
pub const OUTPUT_FORMAT: i64 = 1;

/// The name of the attribute that holds [`OUTPUT_FORMAT`].
pub(crate) const FORMAT_KEY: &str = "output_format";

/// Write `bytes` to `path` by way of the file `tmp` beside it. When this returns, the file and its name are on the disk and not only in the system's memory:
/// what is deleted afterwards (a run's checkpoints) is no longer needed, also after a power cut.
pub(crate) fn write_durably(path: &Path, tmp: &Path, bytes: &[u8]) -> Result<(), String> {
    use std::io::Write;
    let at = |p: &Path, e: std::io::Error| format!("{}: {e}", p.display());
    let mut f = std::fs::File::create(tmp).map_err(|e| at(tmp, e))?;
    f.write_all(bytes).and_then(|()| f.sync_all()).map_err(|e| at(tmp, e))?;
    drop(f);
    std::fs::rename(tmp, path).map_err(|e| at(path, e))?;
    // (the folder holds the name; not every platform can do this, and nothing already written is lost by it)
    let folder = path.parent().filter(|d| !d.as_os_str().is_empty()).unwrap_or(Path::new("."));
    if let Ok(d) = std::fs::File::open(folder) {
        let _ = d.sync_all();
    }
    #[cfg(test)]
    order::note("on the disk", path);
    Ok(())
}

/// What this thread's run did with its files, in order, for tests.
#[cfg(test)]
pub(crate) mod order {
    use std::cell::RefCell;
    use std::path::Path;
    thread_local!(static DONE: RefCell<Vec<String>> = const { RefCell::new(Vec::new()) });
    pub fn note(what: &str, path: &Path) {
        DONE.with_borrow_mut(|d| d.push(format!("{} {what}", path.file_name().unwrap().display())));
    }
    pub fn take() -> Vec<String> {
        DONE.take()
    }
}

/// One time series: column names and rows.
#[derive(Clone, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct Series {
    pub columns: Vec<String>,
    pub rows: Vec<Vec<f64>>,
}

/// All output of one run.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct RunOutput {
    attrs: BTreeMap<String, String>,
    series: BTreeMap<String, Series>,
}

impl RunOutput {
    pub fn new() -> Self {
        Self::default()
    }

    /// A string attribute on the root group (e.g. "version", "git_commit", "run_file").
    pub fn set_attr(&mut self, key: &str, value: &str) {
        self.attrs.insert(key.to_string(), value.to_string());
    }

    /// Declare a series and its columns (idempotent if the columns match).
    pub fn declare(&mut self, name: &str, columns: &[&str]) {
        let cols: Vec<String> = columns.iter().map(|c| c.to_string()).collect();
        let s = self.series.entry(name.to_string()).or_insert_with(|| Series { columns: cols.clone(), rows: Vec::new() });
        assert_eq!(s.columns, cols, "series {name} redeclared with other columns");
    }

    /// Append one row to a declared series.
    pub fn push(&mut self, name: &str, row: &[f64]) {
        let s = self.series.get_mut(name).unwrap_or_else(|| panic!("series {name} not declared"));
        assert_eq!(row.len(), s.columns.len(), "series {name}: {} values for {} columns", row.len(), s.columns.len());
        s.rows.push(row.to_vec());
    }

    /// Whether every series can be written and read back: its name without a slash, its columns' names without a
    /// comma or slash, not empty and each there once. A run asks this before its first step.
    pub(crate) fn check_names(&self) -> crate::Result<()> {
        for (name, s) in &self.series {
            let bad = |what: String| Err(crate::Error::output(format!("series '{name}': {what}")));
            if name.is_empty() || name.contains('/') {
                return bad("its name must not be empty or contain a slash".into());
            }
            for (i, c) in s.columns.iter().enumerate() {
                if c.is_empty() || c.contains([',', '/']) {
                    return bad(format!("the column '{c}' must not be empty or contain a comma or a slash"));
                }
                if s.columns[..i].contains(c) {
                    return bad(format!("two columns are named '{c}'"));
                }
            }
        }
        Ok(())
    }

    pub fn series(&self, name: &str) -> Option<&Series> {
        self.series.get(name)
    }

    pub fn attr(&self, key: &str) -> Option<&str> {
        self.attrs.get(key).map(|s| s.as_str())
    }

    /// Every attribute (key, value), sorted by key.
    pub fn attrs(&self) -> impl Iterator<Item = (&str, &str)> {
        self.attrs.iter().map(|(k, v)| (k.as_str(), v.as_str()))
    }

    /// Every series (name, series), sorted by name.
    pub fn all_series(&self) -> impl Iterator<Item = (&str, &Series)> {
        self.series.iter().map(|(k, v)| (k.as_str(), v))
    }

    /// The HDF5 file image.
    pub fn to_bytes(&self) -> crate::Result<Vec<u8>> {
        self.check_names()?;
        self.to_bytes_s().map_err(crate::Error::output)
    }

    fn to_bytes_s(&self) -> Result<Vec<u8>, String> {
        use hdf5_pure::{AttrValue, FileBuilder};
        let mut b = FileBuilder::new();
        b.set_attr(FORMAT_KEY, AttrValue::I64(OUTPUT_FORMAT));
        for (k, v) in &self.attrs {
            if k == FORMAT_KEY {
                return Err(format!("the attribute {FORMAT_KEY} is the file's own"));
            }
            b.set_attr(k, AttrValue::String(v.clone()));
        }
        for (name, s) in &self.series {
            let mut g = b.create_group(name);
            g.set_attr("columns", AttrValue::String(s.columns.join(",")));
            for (c, col) in s.columns.iter().enumerate() {
                let data: Vec<f64> = s.rows.iter().map(|r| r[c]).collect();
                g.create_dataset(col).with_f64_data(&data);
            }
            b.add_group(g.finish());
        }
        b.finish().map_err(|e| format!("HDF5: {e}"))
    }

    /// Write atomically to `path` (a `.tmp` next to it, then rename), and wait until it is on the disk.
    /// An error is a [`crate::Error::Output`].
    pub fn write(&self, path: &Path) -> crate::Result<()> {
        let bytes = self.to_bytes()?;
        let tmp = path.with_extension("h5.tmp");
        write_durably(path, &tmp, &bytes).map_err(crate::Error::output)
    }

    /// Read a file written by [`RunOutput::write`] (attributes and series).
    /// An error is a [`crate::Error::Output`].
    pub fn read(path: &Path) -> crate::Result<Self> {
        let bytes = std::fs::read(path).map_err(|e| crate::Error::output(format!("{}: {e}", path.display())))?;
        Self::from_bytes(bytes)
    }

    /// Parse an HDF5 file image written by [`RunOutput::to_bytes`]; one of a later [`OUTPUT_FORMAT`] is refused.
    pub fn from_bytes(bytes: Vec<u8>) -> crate::Result<Self> {
        Self::from_bytes_s(bytes).map_err(crate::Error::output)
    }

    fn from_bytes_s(bytes: Vec<u8>) -> Result<Self, String> {
        use hdf5_pure::{AttrValue, File};
        let f = File::from_bytes(bytes).map_err(|e| format!("HDF5: {e}"))?;
        let mut out = RunOutput::new();
        let root = f.root();
        for (k, v) in root.attrs().map_err(|e| format!("HDF5: {e}"))? {
            if k == FORMAT_KEY {
                match v {
                    AttrValue::I64(n) if (1..=OUTPUT_FORMAT).contains(&n) => continue,
                    AttrValue::I64(n) if n > OUTPUT_FORMAT => return Err(format!("{FORMAT_KEY} = {n}: written by a later version of the software; this one reads up to {OUTPUT_FORMAT}")),
                    v => return Err(format!("{FORMAT_KEY} = {v:?} is not a format of the software's outputs")),
                }
            }
            if let AttrValue::String(s) | AttrValue::AsciiString(s) = v {
                out.attrs.insert(k, s);
            }
        }
        for name in root.groups().map_err(|e| format!("HDF5: {e}"))? {
            let g = f.group(&name).map_err(|e| format!("HDF5: {e}"))?;
            let cols = match g.attrs().map_err(|e| format!("HDF5: {e}"))?.get("columns") {
                Some(AttrValue::String(s)) | Some(AttrValue::AsciiString(s)) => s.split(',').map(|c| c.to_string()).collect::<Vec<_>>(),
                _ => return Err(format!("group {name} has no columns attribute")),
            };
            let data: Vec<Vec<f64>> = cols
                .iter()
                .map(|c| f.dataset(&format!("{name}/{c}")).and_then(|d| d.read_f64()).map_err(|e| format!("HDF5: {e}")))
                .collect::<Result<_, _>>()?;
            let n = data.first().map_or(0, |d| d.len());
            let rows = (0..n).map(|i| data.iter().map(|d| d[i]).collect()).collect();
            out.series.insert(name, Series { columns: cols, rows });
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Write and read back: every attribute, series, column and value survives exactly.
    #[test]
    fn round_trip() {
        let mut o = RunOutput::new();
        o.set_attr("version", "0.2.0-dev");
        o.set_attr("run_file", "format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = 0.5\n[gauge]\neta = 2.0\n[evolution.damping]\nkappa1 = 0.02\n");
        o.declare("constraints", &["t", "H_rms", "M_rms"]);
        o.declare("horizon", &["t", "M_irr"]);
        for i in 0..5 {
            let t = i as f64 * 0.25;
            o.push("constraints", &[t, 1e-6 / (1.0 + t), 2e-7 * t]);
            o.push("horizon", &[t, 1.0 - 1e-5 * t]);
        }
        let dir = std::env::temp_dir().join(format!("nr_output_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("run.h5");
        o.write(&path).unwrap();
        let back = RunOutput::read(&path).unwrap();
        assert_eq!(back, o);
        assert!(!path.with_extension("h5.tmp").exists());
        std::fs::remove_dir_all(&dir).ok();
    }

    /// The format of the file is in it, is not one of its attributes, and a later one is refused; a file of before
    /// 0.15, without the attribute, reads.
    #[test]
    fn the_format_is_written_and_a_later_one_refused() {
        use hdf5_pure::{AttrValue, File, FileBuilder};
        let mut o = RunOutput::new();
        o.set_attr("result", "completed");
        o.declare("a", &["t"]);
        let bytes = o.to_bytes().unwrap();
        assert!(matches!(File::from_bytes(bytes.clone()).unwrap().root().attrs().unwrap()["output_format"], AttrValue::I64(1)));
        assert_eq!(RunOutput::from_bytes(bytes).unwrap(), o);
        let file = |format: Option<AttrValue>| {
            let mut b = FileBuilder::new();
            b.set_attr("result", AttrValue::String("completed".into()));
            if let Some(v) = format {
                b.set_attr("output_format", v);
            }
            let mut g = b.create_group("a");
            g.set_attr("columns", AttrValue::String("t".into()));
            g.create_dataset("t").with_f64_data(&[0.5]);
            b.add_group(g.finish());
            RunOutput::from_bytes(b.finish().unwrap())
        };
        assert_eq!(file(None).unwrap().series("a").unwrap().rows, [[0.5]]);
        assert_eq!(file(None), file(Some(AttrValue::I64(1))));
        let e = file(Some(AttrValue::I64(2))).unwrap_err();
        assert_eq!(e, crate::Error::output("output_format = 2: written by a later version of the software; this one reads up to 1"));
        for v in [AttrValue::I64(0), AttrValue::String("1".into())] {
            assert!(file(Some(v)).unwrap_err().contains("is not a format"));
        }
        o.set_attr("output_format", "7");
        assert!(o.to_bytes().unwrap_err().contains("the file's own"));
    }

    /// Names that a file cannot hold, or not give back, are refused.
    #[test]
    fn names_that_do_not_come_back_are_refused() {
        for (series, columns, says) in [("a", &["t", "x,y"][..], "'x,y'"), ("a", &["t", "x/y"], "'x/y'"), ("a", &["t", ""], "''"), ("a", &["t", "x", "x"], "two columns are named 'x'"), ("a/b", &["t"], "series 'a/b'")] {
            let mut o = RunOutput::new();
            o.declare(series, columns);
            let e = o.to_bytes().unwrap_err();
            assert!(matches!(&e, crate::Error::Output { message } if message.contains(says)), "{e}");
        }
    }
}
