//! The complex scalar field on the GPU: CUDA device functions
//! that repeat the processor's Rust operation for operation (fmad off), so boson stars evolve on the card computationally
//! equivalent to the processor (identical to the last bit). The potential's parameters are compiled in as exact bit patterns.

use crate::GpuMatter;
use numerical_relativity::fields::complex_scalar::{ComplexScalarField, Potential};

/// The CUDA of the field's matter functions, operation for operation as `ComplexScalarField`'s Rust.
pub(crate) const COMPLEX_SCALAR_FIELD_CUDA: &str = r#"
__device__ int csym(int i, int j) { const int t[3][3] = {{0,1,2},{1,3,4},{2,4,5}}; return t[i][j]; }
__device__ void cinv(const double* g, double* o, double* det) {
    double xx = g[0], xy = g[1], xz = g[2], yy = g[3], yz = g[4], zz = g[5];
    double d = xx * (yy * zz - yz * yz) - xy * (xy * zz - yz * xz) + xz * (xy * yz - yy * xz);
    o[0] = (yy * zz - yz * yz) / d; o[1] = (xz * yz - xy * zz) / d; o[2] = (xy * yz - xz * yy) / d;
    o[3] = (xx * zz - xz * xz) / d; o[4] = (xy * xz - xx * yz) / d; o[5] = (xx * yy - xy * xy) / d; *det = d;
}
// V and V' = dV/d|phi|^2 (Potential::eval)
__device__ void cs_potential(double a2, double* v, double* dv) {
    if (CS_KIND == 0) { *v = a2; *dv = 1.0; }
    else if (CS_KIND == 1) { *v = a2 + 0.5 * CS_LAMBDA * a2 * a2; *dv = 1.0 + CS_LAMBDA * a2; }
    else { double f = 1.0 - 2.0 * a2 / CS_S2; *v = a2 * f * f; *dv = f * f - 4.0 * a2 * f / CS_S2; }
}
__device__ void matter_stress_energy(const MatterPoint* p, Matter* out) {
    const double* f = p->f;
    double gi[6], det; cinv(p->gamma, gi, &det);
    double a2 = f[0] * f[0] + f[1] * f[1];
    double v, dv; cs_potential(a2, &v, &dv);
    double p2 = f[2] * f[2] + f[3] * f[3];
    double q2 = 0.0;
    for (int c = 0; c < 2; c++) {
        double psi[3] = {f[4 + 3 * c], f[5 + 3 * c], f[6 + 3 * c]};
        for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) q2 += gi[csym(i, j)] * psi[i] * psi[j];
    }
    for (int i = 0; i < 3; i++) for (int j = i; j < 3; j++)
        out->s_ij[csym(i, j)] = f[4 + i] * f[4 + j] + f[7 + i] * f[7 + j] - 0.5 * p->gamma[csym(i, j)] * (q2 - p2 + v);
    for (int i = 0; i < 3; i++) out->s_i[i] = -f[2] * f[4 + i] - f[3] * f[7 + i];
    out->rho = 0.5 * (p2 + q2) + 0.5 * v;
    out->s = -0.5 * q2 + 1.5 * p2 - 1.5 * v;
}
__device__ void matter_rhs(const MatterPoint* p, const MatterDerivs* d, double* out) {
    const double* f = p->f;
    double gi[6], det; cinv(p->gamma, gi, &det);
    double sqrtg = sqrt(det);
    double a2 = f[0] * f[0] + f[1] * f[1];
    double v, dv; cs_potential(a2, &v, &dv);
    double dgi[3][6], dsq[3];
    for (int k = 0; k < 3; k++) {
        for (int a = 0; a < 3; a++) for (int b = a; b < 3; b++) {
            double w = 0.0;
            for (int c = 0; c < 3; c++) for (int e = 0; e < 3; e++) w -= gi[csym(a, c)] * d->dgamma[k][csym(c, e)] * gi[csym(e, b)];
            dgi[k][csym(a, b)] = w;
        }
        double tr = 0.0;
        for (int a = 0; a < 3; a++) for (int b = 0; b < 3; b++) tr += gi[csym(a, b)] * d->dgamma[k][csym(a, b)];
        dsq[k] = 0.5 * sqrtg * tr;
    }
    for (int c = 0; c < 2; c++) {
        double phi = f[c], pi = f[2 + c];
        int o = 4 + 3 * c;
        double psi[3] = {f[o], f[o + 1], f[o + 2]};
        const double* dpi = d->df[2 + c];
        out[c] = p->alpha * pi + p->beta[0] * psi[0] + p->beta[1] * psi[1] + p->beta[2] * psi[2];
        for (int i = 0; i < 3; i++) {
            double w = d->dalpha[i] * pi + p->alpha * dpi[i];
            for (int j = 0; j < 3; j++) w += d->dbeta[i][j] * psi[j] + p->beta[j] * d->df[o + j][i];
            out[o + i] = w;
        }
        double div = 0.0;
        for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) {
            double g = gi[csym(i, j)];
            div += (d->dalpha[i] * sqrtg * g + p->alpha * dsq[i] * g + p->alpha * sqrtg * dgi[i][csym(i, j)]) * psi[j] + p->alpha * sqrtg * g * d->df[o + j][i];
        }
        out[2 + c] = p->beta[0] * dpi[0] + p->beta[1] * dpi[1] + p->beta[2] * dpi[2] + div / sqrtg + p->alpha * p->ktr * pi - p->alpha * dv * phi;
    }
}
__device__ void matter_radiative(int f, double* asym, double* speed) { *asym = 0.0; *speed = 1.0; }
"#;

/// An exact double literal (its bit pattern).
fn exact(x: f64) -> String {
    format!("__longlong_as_double({}LL)", x.to_bits() as i64)
}

/// The CUDA for `potential`: its parameters as constants, then the field's device functions.
pub fn complex_scalar_cuda(potential: &Potential) -> String {
    let (kind, lambda, s2) = match *potential {
        Potential::Mini => (0, 0.0, 1.0),
        Potential::SelfInteracting { lambda } => (1, lambda, 1.0),
        // σ₀² as the Rust computes it (sigma0 * sigma0)
        Potential::Solitonic { sigma0 } => (2, 0.0, sigma0 * sigma0),
    };
    format!("#define CS_KIND {kind}\n#define CS_LAMBDA ({})\n#define CS_S2 ({})\n{COMPLEX_SCALAR_FIELD_CUDA}", exact(lambda), exact(s2))
}

impl GpuMatter for ComplexScalarField {
    fn cuda_source(&self) -> String {
        complex_scalar_cuda(&self.potential)
    }
}

#[cfg(test)]
mod tests;

#[cfg(test)]
mod far_metric_tests;
