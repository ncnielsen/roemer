//! The `fields` observer of a cosmological run: its keys and its times. What it writes is in [`crate::spacetime::cosmology::fields`].

use super::{at_step_or_end, CosmoSystem};
use crate::analysis::fields_output::{FieldsObserver, FieldsSpec};
use crate::run::runfile::{ObserveSpec, RunFile};
use crate::run::{ObserveCx, StepObserver, SystemView};
use crate::spacetime::cosmology::fields::{block, DEFAULT, FIELDS};
use std::path::Path;

/// The keys of a `fields` observer of a cosmological run.
pub fn parse(o: &ObserveSpec) -> Result<FieldsSpec, String> {
    FieldsSpec::parse_with(o, 1, &DEFAULT, &|f| {
        if FIELDS.contains(&f) {
            Ok(())
        } else {
            Err(format!("fields observer: unknown field '{f}' of a cosmological run (one of {})", FIELDS.join(", ")))
        }
    })
}

/// The observer of a run: the shared writer, and the sampling of the periodic box.
pub struct Fields {
    writer: FieldsObserver,
    t_end: f64,
}

impl Fields {
    pub fn new(o: &ObserveSpec, series: &str, run_name: &str, out_dir: &Path, rf: &RunFile) -> Result<Self, String> {
        // the default plane passes through the box's centre point, (n/2)Δx on each axis (as the bump's centre)
        let centre = (rf.grid.points / 2) as f64 * rf.grid.spacing;
        Ok(Self { writer: FieldsObserver::with_spec(parse(o)?, series, run_name, out_dir, [centre; 3]), t_end: rf.evolution.t_end })
    }

    pub fn declare(&self, out: &mut crate::run::output::RunOutput) {
        self.writer.declare(out);
    }
}

impl StepObserver for Fields {
    fn observe(&mut self, cx: &mut ObserveCx) -> crate::Result<Option<Vec<f64>>> {
        let sys: &CosmoSystem = match cx.view {
            SystemView::Cosmology(c) => c,
            _ => return Err("observes cosmological runs only".into()),
        };
        let block = block(&self.writer, &sys.ev)?;
        self.writer.write(cx.out, cx.t, &[block])?;
        Ok(None)
    }
    fn at_step(&mut self, next: &mut f64, every: f64, cx: &mut ObserveCx) -> crate::Result<bool> {
        let t_end = self.t_end;
        at_step_or_end(self, t_end, next, every, cx).map_err(Into::into)
    }
}
