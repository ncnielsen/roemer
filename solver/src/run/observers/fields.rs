//! The `fields` observer: every box of every level, of which the writer ([`FieldsObserver`]) keeps the levels it was asked for.

use super::holes::Unused;
use super::Start;
use crate::analysis::fields_output::FieldsObserver;
use crate::run::observer::{ObserveCx, Observer};
use crate::run::output::RunOutput;
use crate::run::runfile::ObserveSpec;
use crate::run::system::Restore;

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

impl Observer for Fields {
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
