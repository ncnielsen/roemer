//! The spacetime-pumping study as an `nr-run` plugin (roadmap 6x-g): its run files (format 1, frozen, and the
//! older `key = value` form, format 0), its runner and its conversion from format 0 to format 1.
//! Enabled with `cargo install nr-run --features pump`; results are the same as before the plugin interface.
use crate::phase_d::run_spec;
use crate::pump::Focus;
use crate::runfile::{is_toml, parse_any, to_toml};
use numerical_relativity::plugin::StudyPlugin;
use std::path::Path;

/// The plugin; register it as `&numerical_relativity_pump::plugin::Pump`.
pub struct Pump;

impl StudyPlugin for Pump {
    fn name(&self) -> &'static str {
        "pump"
    }

    fn about(&self) -> &'static str {
        "the spacetime-pumping study: run files of format 1 (frozen) and format 0, with the linear partner"
    }

    fn claims(&self, text: &str) -> bool {
        if !is_toml(text) {
            return true; // format 0: `key = value` lines
        }
        text.parse::<toml::Table>().ok().and_then(|t| t.get("format").and_then(|v| v.as_integer())) == Some(1)
    }

    fn check(&self, name: &str, text: &str) -> Result<String, String> {
        let s = parse_any(text)?;
        let (c, p) = (&s.cfg, &s.cfg.protocol);
        let ext = p.extent();
        if p.focus == Focus::Emitter && ext > c.half {
            return Err(format!("the train (extent {ext:.2}) does not fit the box (half {})", c.half));
        }
        let _ = name;
        Ok(format!(
            "n = {}, h = {:.4}, half = {}, t_end = {}, K = {}, A = {}, {:?}, focus {:?}, train extent {ext:.2}, ADM sphere {}, codes {}{}",
            c.n(), c.spacing(), c.half, c.t_end, p.cycles, p.amplitude, p.polarisation, p.focus, c.adm_radius,
            if s.nonlinear { "nonlinear " } else { "" }, if s.linear { "linear" } else { "" }
        ))
    }

    fn run(&self, name: &str, text: &str, out: &Path, log: &mut dyn FnMut(&str)) -> Result<(), String> {
        let s = parse_any(text)?;
        run_spec(&s, out, name, |l| log(l)).map_err(|e| e.to_string())
    }

    fn convert(&self, text: &str) -> Option<Result<String, String>> {
        Some(parse_any(text).map(|s| to_toml(&s)))
    }
}
