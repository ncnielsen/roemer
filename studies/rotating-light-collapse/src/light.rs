//! `[light]`: the electromagnetic field on every box. Plain Maxwell by default; with `cleaning = true` the
//! damped divergence cleaning of Komissarov (2007) in the 3+1 form of Palenzuela, Lehner and Yoshida (2010)
//! (`MaxwellCleaning { kappa }`, plan item S4). Both run on the GPU.

use numerical_relativity::spacetime::matter::{Matter, Maxwell, MaxwellCleaning};
use numerical_relativity::run::registry::{KeySpec, KeyType, Physics};
use std::sync::Arc;

pub const KEYS: &[KeySpec] = &[
    KeySpec { name: "cleaning", ty: KeyType::Bool, doc: "evolve the cleaning fields Ψ and φ (default false)" },
    KeySpec { name: "kappa", ty: KeyType::Number, doc: "with cleaning: the damping rate κ ≥ 0, violations fall as e^(−κt/2) (default 1)" },
];

/// The table, built.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Light {
    /// `Some(κ)`: with cleaning.
    pub cleaning: Option<f64>,
}

impl Physics for Light {
    fn describe(&self) -> String {
        match self.cleaning {
            None => "light: Maxwell's equations on every box".into(),
            Some(k) => format!("light: Maxwell's equations with damped divergence cleaning (κ = {k}) on every box"),
        }
    }
    fn matter(&self) -> Option<Arc<dyn Matter>> {
        Some(match self.cleaning {
            None => Arc::new(Maxwell),
            Some(kappa) => Arc::new(MaxwellCleaning { kappa }),
        })
    }
    fn as_any(&self) -> Option<&dyn std::any::Any> {
        Some(self)
    }
}

/// The registry's build function.
pub fn build(t: &toml::Table) -> Result<Box<dyn Physics>, String> {
    let cleaning = t.get("cleaning").and_then(|v| v.as_bool()).unwrap_or(false);
    let kappa = t.get("kappa").map(|v| v.as_float().or(v.as_integer().map(|i| i as f64)).unwrap_or(f64::NAN));
    match (cleaning, kappa) {
        (false, Some(_)) => Err("kappa is the cleaning's damping rate: set cleaning = true, or leave kappa out".into()),
        (true, Some(k)) if !(k >= 0.0 && k.is_finite()) => Err(format!("kappa = {k}: use κ ≥ 0")),
        (true, k) => Ok(Box::new(Light { cleaning: Some(k.unwrap_or(1.0)) })),
        (false, None) => Ok(Box::new(Light { cleaning: None })),
    }
}
