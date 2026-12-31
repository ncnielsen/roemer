//! Four pieces of one extension for ordinary run files: a ring of waves and a star as initial data, a field with mass, and an observer.
use roemer::extension::*;
use roemer::hydro::eos::Eos;
use roemer::hydro::fluid3d::Tov;
use std::sync::Arc;

/// `kind = "waves:ring_wave"`: φ = A exp(−((ϱ − R)² + z²)/w²) with ϱ² = x² + y², at rest in flat space.
struct RingWave { amplitude: f64, radius: f64, width: f64 }

impl InitialData for RingWave {
    fn describe(&self) -> String { format!("a ring of waves, A = {}, R = {}, w = {}", self.amplitude, self.radius, self.width) }
    fn at(&self, x: [f64; 3], p: &mut PointState) -> Result<()> {
        let from_ring = (x[0] * x[0] + x[1] * x[1]).sqrt() - self.radius;
        p.matter[0] = self.amplitude * (-(from_ring * from_ring + x[2] * x[2]) / (self.width * self.width)).exp();
        Ok(())
    }
}

/// `[extension.waves.massive_scalar]`: ∇²φ = m²φ, with Π = −(∂_t φ − β^a ∂_a φ)/α.
struct MassiveScalar { m: f64 }

impl PointMatter for MassiveScalar {
    fn name(&self) -> &str { "massive-scalar" }
    fn field_names(&self) -> &[&'static str] { &["phi", "pi"] }
    fn stress_energy<T: Real>(&self, at: &Near<T>) -> StressEnergy<T> {
        let (phi, pi, dphi) = (at.f(0), at.f(1), at.d(0));
        let (half, potential) = (T::c(0.5), T::c(self.m * self.m) * phi * phi);
        let gradient = at.dot(&dphi, &dphi);
        let l = half * (pi * pi - gradient - potential);
        at.stress_energy(half * (pi * pi + gradient + potential), dphi.map(|d| pi * d), |a, b| dphi[a] * dphi[b] + at.gamma(a, b) * l)
    }
    fn rates<T: Real>(&self, at: &Near<T>, out: &mut [T]) {
        let (phi, pi, dphi) = (at.f(0), at.f(1), at.d(0));
        out[0] = at.along_shift(&dphi) - at.alpha * pi;
        out[1] = at.along_shift(&at.d(1)) + at.alpha * (at.k * pi - at.laplacian(0) + T::c(self.m * self.m) * phi) - at.dot(&at.dalpha, &dphi);
    }
}

/// `kind = "waves:peak"`: the largest |φ| on the finest level, and φ on the axis at height z.
struct Peak { z: f64 }

impl Observer for Peak {
    fn observe(&mut self, t: f64, view: &View) -> Result<Option<Vec<f64>>> {
        let largest = view.max(view.finest(), |p| p.matter[0].abs());
        let on_axis = view.sample([0.0, 0.0, self.z], |p| p.matter[0])?;
        Ok(Some(vec![t, largest, on_axis]))
    }
}

/// `kind = "waves:star"`: a star in equilibrium, with the Γ of `[fluid.eos]`.
struct Star { k: f64, rho_c: f64, position: [f64; 3], solved: Option<Tov> }

impl InitialData for Star {
    fn describe(&self) -> String { format!("a star of central density {} at {:?}", self.rho_c, self.position) }
    fn positions(&self) -> Vec<[f64; 3]> { vec![self.position] }
    fn prepare(&mut self, run: &RunInfo) -> Result<()> {
        let Some(Eos::GammaLaw(gas)) = run.eos() else { return Err("needs [fluid.eos] kind = \"gamma_law\"".into()) };
        self.solved = Some(Tov::solve(self.k, gas.gamma, self.rho_c));
        Ok(())
    }
    fn at(&self, x: [f64; 3], p: &mut PointState) -> Result<()> {
        let star = self.solved.as_ref().ok_or("not prepared")?;
        let ((gamma, _, lapse, _), [density, _, _, _, pressure]) = star.at([0, 1, 2].map(|a| x[a] - self.position[a]));
        (p.gamma, p.lapse, p.density, p.pressure) = (gamma, lapse, density, pressure);
        Ok(())
    }
}

const RING: &[KeySpec] = &[
    KeySpec::new("amplitude", KeyType::Number).or(1e-3).doc("A"),
    KeySpec::new("radius", KeyType::Number).above(0.0).or(3.0).doc("R"),
    KeySpec::new("width", KeyType::Number).above(0.0).or(1.0).doc("w"),
];
const MASS: &[KeySpec] = &[KeySpec::new("mass", KeyType::Number).from(0.0).required().doc("m")];
const AXIS: &[KeySpec] = &[KeySpec::new("z", KeyType::Number).or(0.0).doc("the height on the axis")];
const STAR: &[KeySpec] = &[
    KeySpec::new("k", KeyType::Number).above(0.0).or(100.0).doc("K of p = K ρ^Γ"),
    KeySpec::new("rho_c", KeyType::Number).above(0.0).required().doc("the central density"),
    KeySpec::new("position", KeyType::Vec3).or_zeros().doc("its centre"),
];

pub struct Waves;

impl Extension for Waves {
    fn name(&self) -> &'static str { "waves" }
    fn about(&self) -> &'static str { "a ring of waves, a field with mass, a star, and the field's peak" }
    fn register(&self, r: &mut Registry) -> Result<()> {
        let ring = InitialDataEntry::new("ring_wave", |t| Ok(Box::new(RingWave { amplitude: number(t, "amplitude"), radius: number(t, "radius"), width: number(t, "width") })));
        r.initial_data(ring.keys(RING).doc("a ring of waves in flat space"))?;
        r.matter(MatterEntry::new("massive_scalar", |t| Ok(Arc::new(MassiveScalar { m: number(t, "mass") }))).keys(MASS).doc("a real scalar field with mass"))?;
        let star = InitialDataEntry::new("star", |t| Ok(Box::new(Star { k: number(t, "k"), rho_c: number(t, "rho_c"), position: vec3(t, "position"), solved: None })));
        r.initial_data(star.keys(STAR).systems(&[SystemKind::FluidTree]).start(Start::Data).doc("a star in equilibrium"))?;
        let peak = ObserverEntry::new("peak", |a| Ok(BuiltObserver::new(["t", "max", "axis"], Peak { z: a.number("z") })));
        r.observer(peak.keys(AXIS).requires(&["[massive_scalar]"]).doc("the largest value of the field, and its value on the axis"))
    }
}

fn main() -> std::process::ExitCode {
    roemer::cli::main_with(std::env::args().skip(1).collect(), &[&Waves])
}
