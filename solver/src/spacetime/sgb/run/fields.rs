//! The `fields` observer of a scalar–Gauss–Bonnet run: its keys and its boxes. What it writes is in [`crate::spacetime::sgb::fields`].

use super::SgbSystem;
use crate::analysis::fields_output::{Block, FieldsObserver, FieldsSpec};
use crate::run::runfile::ObserveSpec;
use crate::run::system::Need;
use crate::run::{ObserveCx, StepObserver, SystemView};
use crate::spacetime::sgb::fields::{block, FIELDS};
use std::path::Path;

/// The keys of a `fields` observer of a run of `levels` levels.
pub fn parse(o: &ObserveSpec, levels: usize) -> Result<FieldsSpec, String> {
    FieldsSpec::parse_with(o, levels, &FIELDS, &|f| {
        if FIELDS.contains(&f) {
            Ok(())
        } else {
            Err(format!("fields observer: unknown field '{f}' of a scalar–Gauss–Bonnet run (one of {})", FIELDS.join(", ")))
        }
    })
}

/// The observer: the shared writer and the sampling of the nested boxes (one per level, centred on the hole).
pub struct Fields {
    writer: FieldsObserver,
}

impl Fields {
    pub fn new(o: &ObserveSpec, levels: usize, series: &str, run_name: &str, out_dir: &Path) -> Result<Self, String> {
        Ok(Self { writer: FieldsObserver::with_spec(parse(o, levels)?, series, run_name, out_dir, [0.0; 3]) })
    }

    pub fn declare(&self, out: &mut crate::run::output::RunOutput) {
        self.writer.declare(out);
    }
}

impl StepObserver for Fields {
    fn needs(&self) -> Need {
        Need::All
    }
    fn observe(&mut self, cx: &mut ObserveCx) -> crate::Result<Option<Vec<f64>>> {
        let sys: &SgbSystem = match cx.view {
            SystemView::Ext(a) => a.downcast_ref::<SgbSystem>().ok_or("a scalar–Gauss–Bonnet observer on another system")?,
            _ => return Err("observes scalar–Gauss–Bonnet runs only".into()),
        };
        let blocks: Vec<Block> = sys
            .tree
            .levels
            .iter()
            .enumerate()
            .filter(|(l, _)| self.writer.spec.levels.contains(l))
            .filter_map(|(l, nodes)| block(&self.writer, l, &nodes[0].grid))
            .collect();
        self.writer.write(cx.out, cx.t, &blocks)?;
        Ok(None)
    }
}
