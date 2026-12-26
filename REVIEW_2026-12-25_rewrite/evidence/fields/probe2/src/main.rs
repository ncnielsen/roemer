// A model that depends on the place: processor against card (kernels emulated on the processor), one box, both boundaries.
use numerical_relativity::spacetime::matter::*;
use numerical_relativity::spacetime::z4c::{Gauge, Z4cParams};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use numerical_relativity_gpu::{verify_matter, GpuMatter};
use std::sync::Arc;
struct Place;
impl Matter for Place {
    fn name(&self) -> &str { "place" }
    fn field_names(&self) -> &[&'static str] { &["ux", "uy", "uz"] }
    fn stress_energy(&self, _: &MatterPoint) -> StressEnergy { StressEnergy { rho: 0.0, s_i: [0.0; 3], s_ij: [0.0; 6], s: 0.0 } }
    fn rhs(&self, p: &MatterPoint, _: &MatterDerivs, out: &mut [f64]) { out.copy_from_slice(&p.x); }
}
impl GpuMatter for Place {
    fn cuda_source(&self) -> String {
        "__device__ void matter_stress_energy(const MatterPoint* p, Matter* out) { out->rho = 0.0; out->s = 0.0; for (int i = 0; i < 3; i++) out->s_i[i] = 0.0; for (int i = 0; i < 6; i++) out->s_ij[i] = 0.0; }\n\
         __device__ void matter_rhs(const MatterPoint* p, const MatterDerivs* d, double* out) { out[0] = p->x[0]; out[1] = p->x[1]; out[2] = p->x[2]; }\n\
         __device__ void matter_radiative(int f, double* asym, double* speed) { *asym = 0.0; *speed = 1.0; }\n".into()
    }
}
fn main() {
    let p = Z4cParams::default().with_gauge(Gauge::frozen());
    for (n, b) in [("radiative", Z4cBoundary::Sommerfeld), ("periodic", Z4cBoundary::Periodic)] {
        let mut g = Z4cGrid::new_with_matter(16, 1.0, b, Arc::new(Place));
        g.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
        let mut q = Z4cGrid::new_with_matter(16, 1.0, b, Arc::new(ScalarField));
        q.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
        for (i, c) in q.raw_mut().chunks_mut(27).enumerate() { c[22] = 1e-3 * (i as f64).sin(); c[23] = 1e-3 * (i as f64).cos(); }
        println!("{n:<10} built-in scalar field: {:?}", verify_matter(&ScalarField, &q, &p, 0.0).map_err(|e| e.to_string()));
        println!("{n:<10} verify_matter: (largest difference, largest value) = {:?}", verify_matter(&Place, &g, &p, 0.0).map_err(|e| e.to_string()));
    }
}
