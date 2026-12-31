//! Observers: measure the system at their times and push rows into the output.

use super::system::{Need, Restore, SystemView};
use crate::run::output::RunOutput;

/// What observers share with each other and with the controllers: the tracked punctures or stars, and the
/// horizons the observers found (per observer index: radius 0 for none, and the centre).
#[derive(Clone, Debug, Default, PartialEq)]
#[non_exhaustive]
pub struct Shared {
    pub tracked: Vec<[f64; 3]>,
    pub horizon_r: Vec<f64>,
    pub horizon_centre: Vec<[f64; 3]>,
    /// The rest-mass budget's last row (its counters and rest mass), for the next row's differences (stars on
    /// refinement boxes).
    pub budget_rows: Option<(crate::hydro::fluid_budget::FluidBudget, Option<f64>)>,
    /// Lines for the run's log, which the loop writes (with the run's name and the time) after the step's observations.
    pub notes: Vec<String>,
}

/// What an observer sees at one step.
#[non_exhaustive]
pub struct ObserveCx<'a> {
    pub view: SystemView<'a>,
    pub t: f64,
    pub s: usize,
    pub dt: f64,
    pub out: &'a mut RunOutput,
    pub shared: &'a mut Shared,
    /// The time from which its outputs are counted ([`ObserverSlot::from`]).
    pub from: f64,
    /// This observer's series name.
    pub series: &'a str,
    /// This observer's index in the run file.
    pub index: usize,
}

/// The next time from + k · every after `after`, k a whole number: of every observer the k-th output is due then, however many went
/// before it (a sum of `every` collects rounding errors).
pub fn next_time(after: f64, every: f64, from: f64) -> f64 {
    // (`after` is mostly such a time itself, to rounding)
    from + (((after - from) / every + 1e-6).floor() + 1.0) * every
}

/// An observer.
pub trait StepObserver {
    /// What it needs from the GPU on steps it does not observe ([`Self::every_step`]).
    fn needs(&self) -> Need {
        Need::Nothing
    }
    /// Whether it does work at every step ([`Self::every_step`], e.g. a Ψ₄ flux).
    fn has_every_step(&self) -> bool {
        false
    }
    fn every_step(&mut self, _cx: &mut ObserveCx) -> crate::Result<()> {
        Ok(())
    }
    /// Whether it observes at step `s`, time `t` (its next time `next`).
    fn is_due(&self, next: f64, t: f64, _s: usize) -> bool {
        t + 1e-9 >= next
    }
    /// One observation: a row for its series, or `None` when it wrote its output itself.
    fn observe(&mut self, cx: &mut ObserveCx) -> crate::Result<Option<Vec<f64>>>;
    /// The next time after an observation (`next`: the one that follows by `every`).
    fn next_after(&self, next: f64, _cx: &ObserveCx) -> f64 {
        next
    }
    /// The step's work: observe when due. Returns whether it observed. The default sets `next` to
    /// the time after it ([`next_time`]) before it observes.
    fn at_step(&mut self, next: &mut f64, every: f64, cx: &mut ObserveCx) -> crate::Result<bool> {
        if cx.t + 1e-9 < *next {
            return Ok(false);
        }
        *next = next_time(*next, every, cx.from);
        if let Some(row) = self.observe(cx)? {
            cx.out.push(cx.series, &row);
        }
        *next = self.next_after(*next, cx);
        Ok(true)
    }
    /// After the step's observations ([`Self::every_step`] and [`Self::at_step`]): `Some(reason)` ends the run
    /// cleanly (a stop condition, e.g. a negative lapse outside a horizon). The loop then records
    /// `result` = "stopped at t = …: <reason>", writes the output and removes the checkpoint, as at the end of a
    /// completed run ([`super::Ending::EndedByObserver`]). Asked at every step; by default never.
    fn stop_request(&mut self) -> Option<String> {
        None
    }
    /// A progress line (Simulation's observers).
    fn log_line(&self, _cx: &ObserveCx) -> Option<String> {
        None
    }
    /// Its state for a checkpoint (observer sections are not scanned for finiteness).
    fn save(&self) -> Vec<f64> {
        Vec::new()
    }
    fn restore(&mut self, _v: &[f64], _mode: Restore) -> crate::Result<()> {
        Ok(())
    }
    /// A branch continues this observer (its state taken over): e.g. tracers declare their series again.
    fn on_branch_kept(&mut self, _out: &mut RunOutput) {}
    /// For a branch whose observer changed: a key under which the original's observer of the same key hands over
    /// its warm start (finding 1.13).
    fn carry_key(&self) -> Option<String> {
        None
    }
}

/// How a slot's checkpoint section is laid out.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SlotLayout {
    /// The observer's state only (Simulation).
    StateOnly,
    /// `next`, then the observer's state (vacuum).
    Next,
    /// `next`, the horizon radius of [`Shared::horizon_r`] at this index, then the observer's state (stars).
    NextRadius,
}

/// One `[[observe]]` of the run file.
pub struct ObserverSlot<'a> {
    pub kind: String,
    /// Its series name: the kind, or `kind_i` when a kind repeats (i from 1).
    pub series: String,
    pub every: f64,
    /// The time from which its outputs are counted: the start of the run (of a branch: of the run it began as).
    pub from: f64,
    pub next: f64,
    pub layout: SlotLayout,
    pub obs: Box<dyn StepObserver + 'a>,
}

impl<'a> ObserverSlot<'a> {
    /// Its section in a checkpoint: `observer/<i>/<kind>`.
    pub fn section_name(&self, i: usize) -> String {
        format!("observer/{i}/{}", self.kind)
    }

    pub fn encode(&self, shared: &Shared, i: usize) -> Vec<f64> {
        let mut v = match self.layout {
            SlotLayout::StateOnly => Vec::new(),
            SlotLayout::Next => vec![self.next],
            SlotLayout::NextRadius => vec![self.next, shared.horizon_r.get(i).copied().unwrap_or(0.0)],
        };
        v.extend(self.obs.save());
        v
    }

    /// Restore from its section's values (`with_next`: also `next`, else only the observer's state and radius).
    pub fn decode(&mut self, v: &[f64], shared: &mut Shared, i: usize, mode: Restore, with_next: bool) -> crate::Result<()> {
        let need = match self.layout {
            SlotLayout::StateOnly => 0,
            SlotLayout::Next => 1,
            SlotLayout::NextRadius => 2,
        };
        if v.len() < need {
            return Err(format!("observer {}: its checkpoint section is too short", i + 1).into());
        }
        if with_next && need >= 1 {
            self.next = v[0];
        }
        if need == 2
            && let Some(r) = shared.horizon_r.get_mut(i)
        {
            *r = v[1];
        }
        self.obs.restore(&v[need..], mode)
    }
}

#[cfg(test)]
mod tests {
    use super::next_time;

    /// The k-th output is due at from + k · every to the last bit, however many went before it; a sum has long left it.
    #[test]
    fn output_times_are_counted_and_not_summed() {
        for (every, from) in [(0.1, 0.0), (1.0 / 3.0, 0.7), (1e-3, 0.0)] {
            let (mut next, mut sum) = (from, from);
            for k in 1..=100_000 {
                next = next_time(next, every, from);
                sum += every;
                assert_eq!(next, from + k as f64 * every);
            }
            assert_ne!(next, sum);
        }
        // from a time between two outputs (a search brought forward) back to the times counted
        assert_eq!(next_time(1.3, 0.5, 0.0), 1.5);
    }
}
