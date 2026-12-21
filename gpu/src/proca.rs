//! The complex Proca field (`numerical_relativity::fields::proca`) on the GPU: CUDA device functions that repeat the
//! processor's Rust operation for operation (fmad off), so Proca stars evolve on the card computationally
//! equivalent (identical to the last bit) to the processor. The mass μ and the damping κ are compiled in as exact bit patterns.

use crate::GpuMatter;
use numerical_relativity::fields::proca::ProcaField;

/// The CUDA of the field's matter functions, operation for operation as `ProcaField`'s Rust.
pub(crate) const PROCA_FIELD_CUDA: &str = r#"
__device__ int psym(int i, int j) { const int t[3][3] = {{0,1,2},{1,3,4},{2,4,5}}; return t[i][j]; }
__device__ void pinv(const double* g, double* o, double* det) {
    double xx = g[0], xy = g[1], xz = g[2], yy = g[3], yz = g[4], zz = g[5];
    double d = xx * (yy * zz - yz * yz) - xy * (xy * zz - yz * xz) + xz * (xy * yz - yy * xz);
    o[0] = (yy * zz - yz * yz) / d; o[1] = (xz * yz - xy * zz) / d; o[2] = (xy * yz - xz * yy) / d;
    o[3] = (xx * zz - xz * xz) / d; o[4] = (xy * xz - xx * yz) / d; o[5] = (xx * yy - xy * xy) / d; *det = d;
}
__device__ void matter_stress_energy(const MatterPoint* p, Matter* out) {
    const double* f = p->f;
    const double* g = p->gamma;
    double gi[6], det; pinv(g, gi, &det);
    double sq = sqrt(det);
    double mu2 = PR_MU * PR_MU;
    double e2 = 0.0, b2 = 0.0, a2 = 0.0, p2 = 0.0;
    double s_i[3] = {0.0, 0.0, 0.0};
    double s_ij[6] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    for (int c = 0; c < 2; c++) {
        double phi = f[0 + c];
        double a[3] = {f[2 + 3 * c], f[3 + 3 * c], f[4 + 3 * c]};
        double e[3] = {f[8 + 3 * c], f[9 + 3 * c], f[10 + 3 * c]};
        double b[3] = {f[14 + 3 * c], f[15 + 3 * c], f[16 + 3 * c]};
        double el[3] = {0.0, 0.0, 0.0}, bl[3] = {0.0, 0.0, 0.0};
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) { el[i] += g[psym(i, j)] * e[j]; bl[i] += g[psym(i, j)] * b[j]; }
            bl[i] /= sq;
        }
        for (int i = 0; i < 3; i++) {
            e2 += el[i] * e[i];
            b2 += bl[i] * b[i];
            for (int j = 0; j < 3; j++) a2 += gi[psym(i, j)] * a[i] * a[j];
        }
        p2 += phi * phi;
        s_i[0] += e[1] * b[2] - e[2] * b[1] + mu2 * phi * a[0];
        s_i[1] += e[2] * b[0] - e[0] * b[2] + mu2 * phi * a[1];
        s_i[2] += e[0] * b[1] - e[1] * b[0] + mu2 * phi * a[2];
        for (int i = 0; i < 3; i++) for (int j = i; j < 3; j++)
            s_ij[psym(i, j)] += -(el[i] * el[j] + bl[i] * bl[j]) + mu2 * a[i] * a[j];
    }
    b2 /= sq;
    double em = 0.5 * (e2 + b2);
    for (int i = 0; i < 3; i++) for (int j = i; j < 3; j++)
        s_ij[psym(i, j)] += g[psym(i, j)] * (em - 0.5 * mu2 * (a2 - p2));
    for (int i = 0; i < 6; i++) out->s_ij[i] = s_ij[i];
    for (int i = 0; i < 3; i++) out->s_i[i] = s_i[i];
    out->rho = em + 0.5 * mu2 * (p2 + a2);
    out->s = em + mu2 * (1.5 * p2 - 0.5 * a2);
}
__device__ void matter_rhs(const MatterPoint* p, const MatterDerivs* d, double* out) {
    const double* f = p->f;
    const double* g = p->gamma;
    double gi[6], det; pinv(g, gi, &det);
    double sq = sqrt(det);
    double mu2 = PR_MU * PR_MU;
    double al = p->alpha;
    const double* be = p->beta;
    double dgi[3][6], dsq[3];
    for (int k = 0; k < 3; k++) {
        for (int a = 0; a < 3; a++) for (int b = a; b < 3; b++) {
            double v = 0.0;
            for (int c = 0; c < 3; c++) for (int e = 0; e < 3; e++) v -= gi[psym(a, c)] * d->dgamma[k][psym(c, e)] * gi[psym(e, b)];
            dgi[k][psym(a, b)] = v;
        }
        double tr = 0.0;
        for (int a = 0; a < 3; a++) for (int b = 0; b < 3; b++) tr += gi[psym(a, b)] * d->dgamma[k][psym(a, b)];
        dsq[k] = 0.5 * sq * tr;
    }
    for (int c = 0; c < 2; c++) {
        int io_phi = 0 + c, io_a = 2 + 3 * c, io_e = 8 + 3 * c, io_b = 14 + 3 * c, io_z = 20 + c;
        double phi = f[io_phi];
        double z = f[io_z];
        double a[3] = {f[io_a], f[io_a + 1], f[io_a + 2]};
        double e[3] = {f[io_e], f[io_e + 1], f[io_e + 2]};
        double b[3] = {f[io_b], f[io_b + 1], f[io_b + 2]};
        double au[3] = {0.0, 0.0, 0.0}, el[3] = {0.0, 0.0, 0.0}, bl[3] = {0.0, 0.0, 0.0};
        for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) {
            au[i] += gi[psym(i, j)] * a[j];
            el[i] += g[psym(i, j)] * e[j];
            bl[i] += g[psym(i, j)] * b[j];
        }
        double diva = 0.0, adal = 0.0, bdphi = 0.0;
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) diva += dgi[i][psym(i, j)] * a[j] + gi[psym(i, j)] * d->df[io_a + j][i];
            diva += au[i] * dsq[i] / sq;
            adal += au[i] * d->dalpha[i];
            bdphi += be[i] * d->df[io_phi][i];
        }
        out[io_phi] = -adal + al * (p->ktr * phi - diva - z) + bdphi;
        for (int i = 0; i < 3; i++) {
            double v = -al * (el[i] + d->df[io_phi][i]) - phi * d->dalpha[i];
            for (int j = 0; j < 3; j++) v += be[j] * d->df[io_a + i][j] + a[j] * d->dbeta[i][j];
            out[io_a + i] = v;
        }
        double q[3][3];
        for (int j = 0; j < 3; j++) for (int k = 0; k < 3; k++) {
            double v = d->dalpha[j] * bl[k];
            for (int l = 0; l < 3; l++) v += al * d->dgamma[j][psym(k, l)] * b[l] + al * g[psym(k, l)] * d->df[io_b + l][j];
            q[j][k] = v / sq - al * bl[k] * dsq[j] / (sq * sq);
        }
        double curl[3] = {q[1][2] - q[2][1], q[2][0] - q[0][2], q[0][1] - q[1][0]};
        for (int i = 0; i < 3; i++) {
            double v = al * p->ktr * e[i] + al * mu2 * au[i] + curl[i] / sq;
            for (int j = 0; j < 3; j++) v += al * gi[psym(i, j)] * d->df[io_z][j] + be[j] * d->df[io_e + i][j] - e[j] * d->dbeta[j][i];
            out[io_e + i] = v;
        }
        double dw[3][3];
        for (int j = 0; j < 3; j++) {
            double db[3] = {d->df[io_b][j], d->df[io_b + 1][j], d->df[io_b + 2][j]};
            const double* dbe = d->dbeta[j];
            double cr1[3] = {dbe[1] * b[2] - dbe[2] * b[1], dbe[2] * b[0] - dbe[0] * b[2], dbe[0] * b[1] - dbe[1] * b[0]};
            double cr2[3] = {be[1] * db[2] - be[2] * db[1], be[2] * db[0] - be[0] * db[2], be[0] * db[1] - be[1] * db[0]};
            for (int k = 0; k < 3; k++) {
                double v = -d->dalpha[j] * el[k];
                for (int l = 0; l < 3; l++) v -= al * d->dgamma[j][psym(k, l)] * e[l] + al * g[psym(k, l)] * d->df[io_e + l][j];
                dw[j][k] = v - cr1[k] - cr2[k];
            }
        }
        out[io_b] = dw[1][2] - dw[2][1];
        out[io_b + 1] = dw[2][0] - dw[0][2];
        out[io_b + 2] = dw[0][1] - dw[1][0];
        double dive = 0.0, bdz = 0.0;
        for (int i = 0; i < 3; i++) {
            dive += d->df[io_e + i][i] + e[i] * dsq[i] / sq;
            bdz += be[i] * d->df[io_z][i];
        }
        out[io_z] = al * (dive + mu2 * phi - PR_KAPPA * z) + bdz;
    }
}
__device__ void matter_radiative(int f, double* asym, double* speed) { *asym = 0.0; *speed = 1.0; }
"#;

/// An exact double literal (its bit pattern).
fn exact(x: f64) -> String {
    format!("__longlong_as_double({}LL)", x.to_bits() as i64)
}

/// The CUDA for a Proca field: μ and κ as constants, then the field's device functions.
pub fn proca_cuda(field: &ProcaField) -> String {
    format!("#define PR_MU ({})\n#define PR_KAPPA ({})\n{PROCA_FIELD_CUDA}", exact(field.mu), exact(field.kappa))
}

impl GpuMatter for ProcaField {
    fn cuda_source(&self) -> String {
        proca_cuda(self)
    }
}

#[cfg(test)]
mod tests;
