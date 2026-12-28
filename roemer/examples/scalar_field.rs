//! A real scalar field with mass, for ordinary run files, on the processor and on cards.
use roemer::extension::*;
use std::sync::Arc;

/// ∇²φ = m²φ, with Π = (∂_t φ − β^a ∂_a φ)/α.
struct Scalar { m: f64 }

impl PointMatter for Scalar {
    fn name(&self) -> &str { "massive-scalar" }
    fn field_names(&self) -> &[&'static str] { &["phi", "pi"] }

    fn stress_energy<T: Real>(&self, at: &Near<T>) -> StressEnergy<T> {
        let (phi, pi, dphi) = (at.f(0), at.f(1), at.d(0));
        let half = T::c(0.5);
        let potential = T::c(self.m * self.m) * phi * phi;
        let (kinetic, gradient) = (pi * pi, at.dot(&dphi, &dphi));
        let l = half * (kinetic - gradient - potential);
        let rho = half * (kinetic + gradient + potential);
        at.stress_energy(rho, dphi.map(|d| -pi * d), |a, b| dphi[a] * dphi[b] + at.gamma(a, b) * l)
    }

    fn rates<T: Real>(&self, at: &Near<T>, out: &mut [T]) {
        let (phi, pi, dphi, dpi) = (at.f(0), at.f(1), at.d(0), at.d(1));
        out[0] = at.along_shift(&dphi) + at.alpha * pi;
        out[1] = at.along_shift(&dpi)
            + at.alpha * (at.k * pi + at.laplacian(0) - T::c(self.m * self.m) * phi)
            + at.dot(&at.dalpha, &dphi);
    }
}

/// φ = A exp(−r²), at rest, in flat space.
struct Pulse { amplitude: f64 }

impl InitialData for Pulse {
    fn describe(&self) -> String { format!("a pulse of the scalar field, A = {}", self.amplitude) }
    fn fill_tree(&self, r: &mut RefinedTree, _cx: &FillCx) -> Result<()> {
        r.fill_flat();
        r.fill_matter(|x, f| f[0] = self.amplitude * (-(x[0] * x[0] + x[1] * x[1] + x[2] * x[2])).exp());
        Ok(())
    }
}

const MASS: &[KeySpec] = &[KeySpec::new("mass", KeyType::Number).from(0.0).required().doc("m, in 1/M")];
const AMPLITUDE: &[KeySpec] = &[KeySpec::new("amplitude", KeyType::Number).or(1e-3).doc("A")];

pub struct ScalarField;

impl Extension for ScalarField {
    fn name(&self) -> &'static str { "scalar" }
    fn about(&self) -> &'static str { "a real scalar field with mass" }
    fn register(&self, r: &mut Registry) -> Result<()> {
        r.matter(MatterEntry::new("scalar", |t| Ok(Arc::new(Scalar { m: number(t, "mass") }))).keys(MASS))?;
        r.initial_data(InitialDataEntry::new("pulse", |t| Ok(Box::new(Pulse { amplitude: number(t, "amplitude") }))).keys(AMPLITUDE))
    }
}

fn main() -> std::process::ExitCode {
    roemer::cli::main_with(std::env::args().skip(1).collect(), &[&ScalarField])
}
