//! The spacetime's equations as a function for a graphics card, printed from the one text of them that the processor uses too
//! (`z4c_rates`). For the comparison with the kernel written by hand (`plan_rebuild_0.17.md`, step 3); no run uses it.

pub use super::oplist::card_text::Order;
use super::oplist::card_text::{Names, HELPERS};
use super::z4c::{Z4cParams, Z4C_FIELDS};
use super::z4c_rates::{write_down, Options};

/// `z4c_rhs_point` of the kernels (`gpu/src/z4c.cu`) for the options of a run, without matter.
pub struct PointFunction {
    /// CUDA C, to stand after the kernels.
    pub source: String,
    /// Operations in double precision at a point, a division counted as 8.
    pub operations: usize,
    /// The most numbers a point keeps at a time in the order of the text, before a compiler changes it.
    pub alive: usize,
}

/// The numbers a point needs; their order is that of `z4c_rates::write_down`.
const NUMBERS: [&str; 7] = ["h", "eps_ko", "ko_shift", "floor", "kappa1", "kappa2", "eta"];

impl PointFunction {
    pub fn new(p: &Z4cParams, eps_ko: f64, how: Order) -> Self {
        let text = write_down(&Options::new(p, eps_ko, false, 0)).card_text(&Names { params: &NUMBERS }, how);
        let fields: String = (0..Z4C_FIELDS).map(|f| format!("const double* __restrict__ f{f} = u + {f} * npts + p;\n")).collect();
        let numbers = NUMBERS.map(|n| format!("double {n}")).join(", ");
        let source = format!(
            "{HELPERS}
// the same operations with every division as one, for a point with numbers out of the usual range
APART __device__ void z4c_point_exact(const double* __restrict__ u, long long npts, long long p, int sx, int sy, {numbers}, double* rv) {{
{fields}{}}}
__device__ void z4c_rhs_point(const double* __restrict__ u, int ix, int iy, int iz, int n, Stored x0, Stored nxl, int nf, double h, double eps_ko, double ko_shift,
                              double kappa1, double kappa2, double eta, int evolve_lapse, int harmonic, int evolve_shift, double* rv_out, double chi_floor) {{
const long long npts = STORED_POINTS(nxl, n);
const long long p = STORED_INDEX(ix, iy, iz, x0, n);
const long long S[3] = STORED_STRIDES(x0, n);
const int sx = (int)S[0], sy = (int)S[1];
const double floor = chi_floor > 0.0 ? chi_floor : CHI_FLOOR;
unsigned outside = 0;
double rv[{Z4C_FIELDS}];
{{
{fields}{}}}
if (outside) {{
    double again[{Z4C_FIELDS}];
    NOTHING(0)  // (or the compiler keeps the values read above for this)
    z4c_point_exact(u + none0, npts, p, sx, sy, {}, again);
    for (int f = 0; f < {Z4C_FIELDS}; f++) rv[f] = again[f];
}}
for (int f = 0; f < {Z4C_FIELDS}; f++) rv_out[f] = rv[f];
}}
",
            text.exact,
            text.fast,
            NUMBERS.join(", ")
        );
        Self { source, operations: text.sizes[0].0, alive: text.sizes[0].1 }
    }
}
