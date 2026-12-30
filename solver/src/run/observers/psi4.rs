//! The `psi4` observer: the modes (2, 0) and (2, 2) of Ψ₄ on one sphere of the coarsest level, and the energy radiated through it, for
//! which Ψ₄ is accumulated at every step. And the note in the output of every run that records Ψ₄.

use super::holes::Kept;
use crate::analysis::psi4::{psi4_mode, psi4_on, Psi4Flux, Psi4Vectors, PSI4_VECTORS};
use crate::analysis::sampler::Sampler;
use crate::analysis::sphere::SphereQuadrature;
use crate::analysis::waveforms::{modes, RINGS};
use crate::run::observer::{ObserveCx, StepObserver};
use crate::run::output::RunOutput;
use crate::run::runfile::{ObserveSpec, RunFile};
use crate::run::runner::reach::psi4_radius;
use crate::run::runner::{key_f64, key_usize};
use crate::run::system::{Need, Restore};
use crate::run::wave_marks;

/// Name the vectors in the output of a run that records Ψ₄.
pub(crate) fn note_vectors(rf: &RunFile, out: &mut RunOutput) {
    let field = |v: &toml::Value| v.as_str().is_some_and(|s| s.contains("psi4"));
    if rf.observe.iter().any(|o| matches!(o.kind.as_str(), "waves" | "psi4") || o.keys.get("fields").and_then(|v| v.as_array()).is_some_and(|a| a.iter().any(field))) {
        out.set_attr(PSI4_VECTORS, &Psi4Vectors::Orthonormal.to_string());
    }
}

pub(super) struct Psi4 {
    sphere: SphereQuadrature,
    flux: Psi4Flux,
    energy: f64,
}

impl Psi4 {
    pub fn new(o: &ObserveSpec, boxes: &Sampler) -> Self {
        let b = &boxes.level(0)[0];
        let sphere = SphereQuadrature::new(key_f64(o, "radius", psi4_radius(b.half_width(), b.grid.h())), key_usize(o, "n_theta", RINGS));
        Self { flux: Psi4Flux::new(sphere.clone()), sphere, energy: 0.0 }
    }

    fn values(&self, cx: &ObserveCx) -> Vec<[f64; 2]> {
        psi4_on(cx.view.boxes().level(0)[0].grid, std::slice::from_ref(&self.sphere)).remove(0)
    }
}

impl StepObserver for Psi4 {
    fn needs(&self) -> Need {
        Need::Level(0)
    }
    fn has_every_step(&self) -> bool {
        true
    }
    fn every_step(&mut self, cx: &mut ObserveCx) -> crate::Result<()> {
        let (de, _) = self.flux.add(&self.values(cx), cx.dt);
        self.energy += de * cx.dt;
        Ok(())
    }
    fn observe(&mut self, cx: &mut ObserveCx) -> crate::Result<Option<Vec<f64>>> {
        let (sphere, psi4) = (&self.sphere, self.values(cx));
        wave_marks::keep(cx, sphere.n_theta);
        // (the orders up to 4, as many as `waves` reads where nothing is given)
        let read = modes(sphere, &psi4, 4);
        // (an earlier row holds |ψ₄₂₀| and |ψ₄₂₂|; (2,−2) is taken as (2,2))
        wave_marks::look_at(cx, &[wave_marks::carried(sphere, &psi4, &read)], sphere.n_theta, 4, |r, _| (r[1] * r[1] + 2.0 * r[2] * r[2]).sqrt());
        let size = |m: i64| {
            let v = psi4_mode(sphere, &psi4, 2, m);
            (v[0] * v[0] + v[1] * v[1]).sqrt()
        };
        Ok(Some(vec![cx.t, size(0), size(2), self.energy]))
    }
    fn save(&self) -> Vec<f64> {
        Kept { flux: Some((self.flux.checkpoint_state(), self.energy)), ..Kept::default() }.encode()
    }
    fn restore(&mut self, v: &[f64], _mode: Restore) -> crate::Result<()> {
        let Some((state, energy)) = Kept::decode(v)?.flux else { return Ok(()) };
        if Psi4Flux::rings_of_state(&state) != Some(self.sphere.n_theta) {
            return Err(crate::Error::checkpoint("a psi4 observer's integrals are not those of its sphere"));
        }
        self.flux.restore_state(&state);
        self.energy = energy;
        Ok(())
    }
}
