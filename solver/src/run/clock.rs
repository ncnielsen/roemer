//! The run's time grid.

/// Steps of a constant `dt` from `t0`: step `s` is at `t0 + s·dt`. Computationally equivalent (identical to the last
/// bit) to the 0.9 loops' `s·dt` when `t0 = 0` (`0.0 + x == x` for x ≥ 0), and their `t0 + s·dt` for a branch with
/// another time step.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Clock {
    /// The time of step 0.
    pub t0: f64,
    /// The time step.
    pub dt: f64,
    /// The first step this run takes (0, or the step of the checkpoint it resumed from).
    pub first: usize,
    /// The last step: the run observes step `steps` and stops there.
    pub steps: usize,
}

impl Clock {
    /// The time of step `s`.
    pub fn t(&self, s: usize) -> f64 {
        self.t0 + s as f64 * self.dt
    }

    /// The header table `[clock]` at step `s`: `step`, `steps`, and `t0`, `dt`, `t` as the hex of their bits.
    pub fn header(&self, s: usize) -> toml::Table {
        let mut c = toml::Table::new();
        c.insert("step".into(), toml::Value::Integer(s as i64));
        c.insert("steps".into(), toml::Value::Integer(self.steps as i64));
        c.insert("t0".into(), hex(self.t0));
        c.insert("dt".into(), hex(self.dt));
        c.insert("t".into(), hex(self.t(s)));
        c
    }
}

/// Where a run from `t0` in steps of `dt` ends when `t_end` is not a whole number of steps: the nearest step's time, with
/// the reason, e.g. "0.25 (t_end = 0.3 is not a whole number of steps of 0.125)". `None`: it ends at `t_end`.
pub fn end_beside(t_end: f64, t0: f64, dt: f64) -> Option<String> {
    let r = (t_end - t0) / dt;
    let steps = r.round().max(0.0);
    if (r - steps).abs() <= 1e-6 {
        return None;
    }
    // (nine digits: 15 steps of 0.1 are 1.5, not 1.5000000000000002)
    let short = |x: f64| format!("{x:.9e}").parse().unwrap_or(x);
    let from = if t0 == 0.0 { String::new() } else { format!(" from t = {}", short(t0)) };
    Some(format!("{} (t_end = {t_end} is not a whole number of steps of {}{from})", short(t0 + steps * dt), short(dt)))
}

fn hex(x: f64) -> toml::Value {
    toml::Value::String(format!("{:016x}", x.to_bits()))
}

/// A checkpoint's clock as written in its header: (step, steps, t0, dt, t); the times `None` where the header lacks
/// them (Simulation's version-3 checkpoints hold steps only).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SavedClock {
    pub step: usize,
    pub steps: usize,
    pub t0: Option<f64>,
    pub dt: Option<f64>,
    pub t: Option<f64>,
}

impl SavedClock {
    /// Read the header's `[clock]`.
    pub fn of(header: &toml::Table) -> Result<Self, String> {
        let c = header.get("clock").and_then(|v| v.as_table()).ok_or("the checkpoint has no [clock]")?;
        let int = |k: &str| c.get(k).and_then(|v| v.as_integer()).filter(|v| *v >= 0).map(|v| v as usize).ok_or(format!("[clock] {k} is missing"));
        let time = |k: &str| -> Result<Option<f64>, String> {
            c.get(k).map(|v| v.as_str().and_then(|s| u64::from_str_radix(s, 16).ok()).map(f64::from_bits).ok_or(format!("[clock] {k} is not the hex of an f64"))).transpose()
        };
        Ok(Self { step: int("step")?, steps: int("steps")?, t0: time("t0")?, dt: time("dt")?, t: time("t")? })
    }
}
