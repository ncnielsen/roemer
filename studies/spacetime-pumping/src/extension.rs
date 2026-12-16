//! The spacetime-pumping study as a `roemer` extension (roadmap 6x-g): its run files (format 1, frozen, and the
//! older `key = value` form, format 0), its runner and its conversion from format 0 to format 1.
//! Enabled with `cargo install roemer --features pump`; results are the same as before the extension interface.
use crate::phase_c::InitialData;
use crate::phase_d::{needs_initial_data, run_spec, run_spec_prepared};
use crate::pump::Focus;
use crate::runfile::{is_toml, parse_any, to_toml};
use numerical_relativity::extension::{Extension, Prepared};
use std::path::Path;

/// The extension; register it as `&numerical_relativity_pump::extension::Pump`.
pub struct Pump;

impl Extension for Pump {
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

    fn evolves_on_gpu(&self, text: &str) -> bool {
        parse_any(text).is_ok_and(|s| s.cfg.gpu)
    }

    /// The nonlinear run's CTT initial data (roadmap 3w-a), if the run would solve them now.
    fn prepare(&self, name: &str, text: &str, out: &Path) -> Option<Result<Prepared, String>> {
        let s = match parse_any(text) {
            Ok(s) => s,
            Err(e) => return Some(Err(e)),
        };
        if !needs_initial_data(&s, out, name) {
            return None;
        }
        Some(Ok(Box::new(InitialData::solve(&s.cfg))))
    }

    fn run_prepared(&self, name: &str, text: &str, out: &Path, prepared: Prepared, log: &mut dyn FnMut(&str)) -> Result<(), String> {
        let s = parse_any(text)?;
        let d = prepared.downcast::<InitialData>().map_err(|_| "prepared data of another extension".to_string())?;
        run_spec_prepared(&s, out, name, Some(*d), |l| log(l)).map_err(|e| e.to_string())
    }
}
