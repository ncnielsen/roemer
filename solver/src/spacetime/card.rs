//! The spacetime's equations as functions for a graphics card, printed from the one text of them that the processor uses too
//! (`z4c_rates`, `weyl`, `gh::equations`).

use super::oplist::card_text::{Names, HELPERS};
use super::gh::equations::{card_names, write_down_for_card, GhParams};
use super::weyl;
use super::z4c::Z4C_FIELDS;
pub use super::matter_rates::Written;
pub use super::z4c_rates::Options;
use super::z4c_rates::{write_down, SOURCES};

/// `z4c_rhs_point` of the kernels (`gpu/src/z4c.cu`) for the options of a run. Of matter that is not [`Written`] the
/// stress-energy and the rates of its own fields come from `matter_at_point` there, which calls the model's functions.
pub struct PointFunction {
    /// CUDA C, to stand after the kernels.
    pub source: String,
    /// Operations in double precision at a point, a division counted as 8.
    pub operations: usize,
    /// The most numbers a point keeps at a time in the order of the text, before a compiler changes it.
    pub alive: usize,
}

/// The numbers a point needs; their order is that of `z4c_rates::write_down`.
const NUMBERS: [&str; 8] = ["h", "eps_ko", "ko_shift", "floor", "kappa1", "kappa2", "eta", "matter_floor"];

impl PointFunction {
    pub fn new(o: &Options) -> Self {
        let text = write_down(o).card_text(&Names { params: &NUMBERS });
        let all = Z4C_FIELDS + o.others();
        let (matter, given, given_type) = match o.others() {
            _ if !o.has_inputs() => (String::new(), "", ""),
            m => (format!("double x[{}];\nmatter_at_point(u, npts, p, S, ix, iy, iz, n, {m}, h, chi_floor, x);\n", SOURCES + m), "x, ", "const double* x, "),
        };
        let fields: String = (0..all).map(|f| format!("const double* __restrict__ f{f} = u + {f} * npts + p;\n")).collect();
        let numbers = NUMBERS.map(|n| format!("double {n}")).join(", ");
        let source = format!(
            "{HELPERS}
// the same operations with every division as one, for a point with numbers out of the usual range
APART __device__ void z4c_point_exact(const double* __restrict__ u, long long npts, long long p, int sx, int sy, {numbers}, {given_type}double* rv) {{
#ifdef IN_PIECES
{}#else
{fields}{}#endif
}}
__device__ void z4c_rhs_point(const double* __restrict__ u, int ix, int iy, int iz, int n, Stored x0, Stored nxl, int nf, double h, double eps_ko, double ko_shift,
                              double kappa1, double kappa2, double eta, double* rv_out, double chi_floor) {{
const long long npts = STORED_POINTS(nxl, n);
const long long p = STORED_INDEX(ix, iy, iz, x0, n);
const long long S[3] = STORED_STRIDES(x0, n);
const int sx = (int)S[0], sy = (int)S[1];
const double floor = chi_floor > 0.0 ? chi_floor : CHI_FLOOR, matter_floor = chi_floor > 0.0 ? chi_floor : __longlong_as_double({}LL);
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
            text.exact_in_pieces,
            text.exact,
            f64::NEG_INFINITY.to_bits() as i64,
            text.fast,
            NUMBERS.join(", ")
        );
        Self { source, operations: text.sizes.0, alive: text.sizes.1 }
    }
}

/// `gh_rhs_point` of the kernels (`gpu/src/gh.cu`), for the gauge of `p`: to stand after them, with `GH_PRINTED` defined before.
pub fn harmonic_function(p: &GhParams) -> PointFunction {
    let params: [String; 7] = std::array::from_fn(|k| format!("prm[{k}]"));
    let text = write_down_for_card(p).card_text(&Names { params: &params.each_ref().map(|p| p.as_str()) });
    // the numbers that it reads by the names of the function's arguments
    let named = |text: &str| card_names().iter().enumerate().fold(text.to_string(), |t, (k, name)| t.replace(&format!("x[{k}]"), name));
    let arguments = "const double* u, const double dg[3][10], const double ddg[6][10], const double dq[3][10], const double dhs[3][4], const double* prm";
    // (without the damped-wave gauge nothing is divided twice by the same number, so there is no point to compute again)
    let (second, outside, again) = if text.fast.contains("outside") {
        let second = format!("APART __device__ void gh_point_exact({arguments}, double* rv) {{\n{}}}\n", named(&text.exact));
        (second, "unsigned outside = 0;\n", "if (outside) gh_point_exact(u, dg, ddg, dq, dhs, prm, rv);\n")
    } else {
        Default::default()
    };
    let source = format!(
        "{HELPERS}
#define eos_ln gh_ln
#ifdef IN_PIECES
// (AMD's compiler takes several times as long for the other text)
__device__ void gh_rhs_point({arguments}, double* rv) {{
const long long p = 0;
{}}}
#else
{second}__device__ void gh_rhs_point({arguments}, double* rv) {{
{outside}{{
{}}}
{again}}}
#endif
",
        named(&text.exact_in_pieces),
        named(&text.fast)
    );
    PointFunction { source, operations: text.sizes.0, alive: text.sizes.1 }
}

/// `k_physical_point` and `weyl_point` of the kernels (`gpu/src/weyl.cu`): K_ij, and E_ij and B_ij of the Weyl tensor. Every division is one, as in
/// the equations: they are computed only for waves and output, so a quicker text with a second one for far numbers is not worth its compilation.
pub fn weyl_functions() -> String {
    let field = |k: usize, of: &str, number: usize| format!("const double* __restrict__ f{k} = {of} + {number} * npl + pl;\n");
    let whole: String = (0..Z4C_FIELDS).map(|f| field(f, "u", f)).collect();
    let read: String = (0..weyl::READS).map(|k| weyl::EVOLVED.get(k).map_or_else(|| field(k, "kp", k - weyl::EVOLVED.len()), |&f| field(k, "u", f))).collect();
    format!(
        "__device__ void k_physical_point(const double* __restrict__ u, double* __restrict__ kp, long long npl, long long pl) {{
{whole}double rv[6];
{}for (int c = 0; c < 6; c++) kp[c * npl + pl] = rv[c];
}}
__device__ void weyl_point(const double* __restrict__ u, const double* __restrict__ kp, long long npl, long long pl, const long long* S, double h, double* rv) {{
const int sx = (int)S[0], sy = (int)S[1];
{read}{}}}
",
        weyl::write_down_k().exact_text(&Names { params: &[] }),
        weyl::write_down().exact_text(&Names { params: &["h"] }),
    )
}
