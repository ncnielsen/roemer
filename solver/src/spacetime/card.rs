//! The spacetime's equations as a function for a graphics card, printed from the one text of them that the processor uses too
//! (`z4c_rates`).

pub use super::oplist::card_text::Order;
use super::oplist::card_text::{Names, HELPERS};
use super::z4c::Z4C_FIELDS;
pub use super::z4c_rates::Options;
use super::z4c_rates::{write_down, SOURCES};

/// `z4c_rhs_point` of the kernels (`gpu/src/z4c.cu`) for the options of a run. With matter its stress-energy and the rates of its own fields come
/// from `matter_at_point` there, which calls the model's functions.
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
    pub fn new(o: &Options, how: Order) -> Self {
        let text = write_down(o).card_text(&Names { params: &NUMBERS }, how);
        let all = Z4C_FIELDS + o.others();
        let (matter, given, given_type) = match o.others() {
            0 => (String::new(), "", ""),
            m => (format!("double x[{}];\nmatter_at_point(u, npts, p, S, ix, iy, iz, n, {m}, h, chi_floor, x);\n", SOURCES + m), "x, ", "const double* x, "),
        };
        let fields: String = (0..all).map(|f| format!("const double* __restrict__ f{f} = u + {f} * npts + p;\n")).collect();
        let numbers = NUMBERS.map(|n| format!("double {n}")).join(", ");
        let source = format!(
            "{HELPERS}
// the same operations with every division as one, for a point with numbers out of the usual range
APART __device__ void z4c_point_exact(const double* __restrict__ u, long long npts, long long p, int sx, int sy, {numbers}, {given_type}double* rv) {{
{fields}{}}}
__device__ void z4c_rhs_point(const double* __restrict__ u, int ix, int iy, int iz, int n, Stored x0, Stored nxl, int nf, double h, double eps_ko, double ko_shift,
                              double kappa1, double kappa2, double eta, int evolve_lapse, int harmonic, int evolve_shift, double* rv_out, double chi_floor) {{
const long long npts = STORED_POINTS(nxl, n);
const long long p = STORED_INDEX(ix, iy, iz, x0, n);
const long long S[3] = STORED_STRIDES(x0, n);
const int sx = (int)S[0], sy = (int)S[1];
const double floor = chi_floor > 0.0 ? chi_floor : CHI_FLOOR;
{matter}unsigned outside = 0;
double rv[{all}];
{{
{fields}{}}}
if (outside) {{
    double again[{all}];
    NOTHING(0)  // (or the compiler keeps the values read above for this)
    z4c_point_exact(u + none0, npts, p, sx, sy, {}, {given}again);
    for (int f = 0; f < {all}; f++) rv[f] = again[f];
}}
for (int f = 0; f < {all}; f++) rv_out[f] = rv[f];
}}
",
            text.exact,
            text.fast,
            NUMBERS.join(", ")
        );
        Self { source, operations: text.sizes[0].0, alive: text.sizes[0].1 }
    }
}
