//! Controllers: act on the system between observations and steps (tracking, moving boxes, regridding, excision,
//! counters), each with its own checkpoint state.

use super::system::{Restore, StepFailure};
use super::Env;
use crate::run::checkpoint::{Checkpoint, Section};

/// A controller of systems of type `S`.
pub trait Controller<S: ?Sized> {
    /// Its name (its checkpoint sections are `controller/<name>…`).
    fn name(&self) -> &'static str;
    /// After the step's observations.
    fn after_observe(&mut self, _sys: &mut S, _env: &mut Env) -> Result<(), StepFailure> {
        Ok(())
    }
    /// After the step (`env.t` is still the step's start).
    fn after_step(&mut self, _sys: &mut S, _env: &mut Env) -> Result<(), StepFailure> {
        Ok(())
    }
    /// Text appended to the progress line.
    fn progress_note(&self) -> String {
        String::new()
    }
    /// Its checkpoint sections.
    fn save(&self, _env: &Env) -> Vec<Section> {
        Vec::new()
    }
    /// [`Controller::save`] with the system at hand, its state up to date on the processor: this is what a checkpoint calls.
    fn save_with(&self, _sys: &S, env: &Env) -> Vec<Section> {
        self.save(env)
    }
    /// Take its state over from a checkpoint (a resume or a branch); also sees the system (to set it up again).
    fn restore(&mut self, _ck: &Checkpoint, _sys: &mut S, _env: &mut Env, _mode: Restore) -> Result<(), String> {
        Ok(())
    }
    /// Before the first step, after any restore, before the system's own [`super::System::start`] (so that the GPU
    /// stepper is made from processor objects already set up).
    fn start(&mut self, _sys: &mut S, _env: &mut Env) -> Result<(), String> {
        Ok(())
    }
}
