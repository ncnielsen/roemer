//! The `fields` observer: every box of every level, of which the writer ([`FieldsObserver`]) keeps the levels it was asked for;
//! and its keys, read for this and every other system's `fields`.

use super::holes::Unused;
use super::Start;
use crate::analysis::fields_output::{field_info, FieldsObserver, FieldsSpec, FIELDS};
use crate::run::observer::{ObserveCx, StepObserver};
use crate::run::output::RunOutput;
use crate::run::registry::{keys::Keys, table as rows};
use crate::run::runfile::ObserveSpec;
use crate::run::system::Restore;
use std::path::Path;

impl FieldsSpec {
    /// Parse the observer's keys for a run of `n_levels` levels (`star`: a fluid run, which adds `rho` to the
    /// default fields and allows the fluid's).
    pub fn parse(o: &ObserveSpec, n_levels: usize, star: bool) -> Result<Self, String> {
        let default: &[&str] = if star { &["alpha", "chi", "K", "H", "rho"] } else { &["alpha", "chi", "K", "H"] };
        Self::parse_with(o, n_levels, default, &|f| match field_info(f) {
            None => Err(format!("fields observer: unknown field '{f}' (one of {})", FIELDS.iter().map(|f| f.0).collect::<Vec<_>>().join(", "))),
            Some((_, true)) if !star => Err(format!("fields observer: '{f}' needs a fluid (initial_data kind = \"tov\")")),
            _ => Ok(()),
        })
    }

    /// [`FieldsSpec::parse`] for a system with its own fields: `default` without the key `fields`, `known` refuses a
    /// name.
    pub(crate) fn parse_with(o: &ObserveSpec, n_levels: usize, default: &[&str], known: &dyn Fn(&str) -> Result<(), String>) -> Result<Self, String> {
        let t: toml::Table = o.keys.clone().into_iter().collect();
        let t = Keys::read(&t, "", rows::FIELDS).map_err(|e| format!("fields observer: {e}"))?;
        let fields: Vec<String> = t.words("fields").unwrap_or(default.to_vec()).into_iter().map(String::from).collect();
        if fields.is_empty() {
            return Err("fields observer: the list of fields is empty".into());
        }
        for (i, f) in fields.iter().enumerate() {
            known(f)?;
            if fields[..i].contains(f) {
                return Err(format!("fields observer: '{f}' is listed twice"));
            }
        }
        let levels = match o.keys.get("levels") {
            None => (0..n_levels).collect(),
            Some(toml::Value::Array(a)) => {
                let mut v = Vec::new();
                for x in a {
                    match x.as_integer() {
                        Some(l) if l >= 1 && (l as usize) <= n_levels => v.push(l as usize - 1),
                        _ => return Err(format!("fields observer: levels must be \"all\" or a list of levels 1 to {n_levels}")),
                    }
                }
                v.sort();
                v.dedup();
                if v.is_empty() {
                    return Err("fields observer: the list of levels is empty".into());
                }
                v
            }
            Some(_) => (0..n_levels).collect(),
        };
        let normal = t.opt_word("plane").and_then(|p| ["yz", "xz", "xy"].iter().position(|n| *n == p));
        let at = t.opt_num("plane_at");
        if at.is_some() && normal.is_none() {
            return Err("fields observer: plane_at needs plane".into());
        }
        let (stride, bytes) = (t.int("stride"), if t.word("precision") == "single" { 4 } else { 8 });
        Ok(Self { fields, levels, stride, bytes, plane: normal.map(|a| (a, at)) })
    }
}

impl FieldsObserver {
    pub fn new(o: &ObserveSpec, series: &str, run_name: &str, out_dir: &Path, n_levels: usize, star: bool, centre: [f64; 3]) -> Result<Self, String> {
        Ok(Self::with_spec(FieldsSpec::parse(o, n_levels, star)?, series, run_name, out_dir, centre))
    }
}

pub(super) struct Fields {
    writer: FieldsObserver,
    kept: Unused,
}

impl Fields {
    pub fn new(o: &ObserveSpec, s: &Start) -> Result<Self, String> {
        let writer = FieldsObserver::new(o, &o.name, s.name, s.out_dir, s.boxes.levels(), !s.holes(), s.boxes.centre)?;
        Ok(Self { writer, kept: Unused::of(s) })
    }

    pub fn declare(&self, out: &mut RunOutput) {
        self.writer.declare(out);
    }
}

impl StepObserver for Fields {
    fn observe(&mut self, cx: &mut ObserveCx) -> crate::Result<Option<Vec<f64>>> {
        let boxes = cx.view.boxes();
        self.writer.observe(cx.out, cx.t, boxes.all())?;
        Ok(None)
    }
    fn save(&self) -> Vec<f64> {
        self.kept.save()
    }
    fn restore(&mut self, v: &[f64], _mode: Restore) -> crate::Result<()> {
        self.kept.restore(v)
    }
}
