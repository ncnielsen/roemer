// text copied from solver/src/analysis/horizon.rs (private functions)
/// The normalisation N_l^m = √((2l+1)/(4π) · (l−m)!/(l+m)!) of `sphere::ylm`, computed as it does there.
fn ylm_norm(l: usize, am: usize) -> f64 {
    let mut ratio = 1.0;
    for k in (l - am + 1)..=(l + am) {
        ratio /= k as f64;
    }
    ((2 * l + 1) as f64 / (4.0 * std::f64::consts::PI) * ratio).sqrt()
}

/// [`ylm_norm`] for l ≤ `NORM_TABLE_L` (at l (l + 1)/2 + m), computed once: the surface is evaluated millions of
/// times per search, and these divisions were a good part of it.
const NORM_TABLE_L: usize = 32;
fn ylm_norm_table() -> &'static [f64] {
    static TABLE: std::sync::OnceLock<Vec<f64>> = std::sync::OnceLock::new();
    TABLE.get_or_init(|| (0..=NORM_TABLE_L).flat_map(|l| (0..=l).map(move |am| ylm_norm(l, am))).collect())
}

/// All real harmonics [`real_ylm`] with l ≤ `l_max` at one point, in (l, m) order, m = −l..l. Computationally
/// equivalent (identical to the last bit) to the values of [`real_ylm`] (the same normalisation, the same Legendre
/// recurrence and the same products, see `sphere::ylm`), but each recurrence is run once per m instead of once per
/// (l, m).
pub fn real_ylm_all(l_max: usize, theta: f64, phi: f64) -> Vec<f64> {
    let norms = (l_max <= NORM_TABLE_L).then(ylm_norm_table);
    let x = theta.cos();
    let s = (1.0 - x * x).max(0.0).sqrt();
    let mut out = vec![0.0; (l_max + 1) * (l_max + 1)];
    let mut pmm = 1.0;
    let mut fact = 1.0;
    for am in 0..=l_max {
        if am > 0 {
            // P_m^m = (−1)^m (2m−1)!! (1−x²)^{m/2}, one more factor per m
            pmm *= -fact * s;
            fact += 2.0;
        }
        let (sn, cs) = (am as f64 * phi).sin_cos();
        let (mut p0, mut p1) = (pmm, x * (2 * am + 1) as f64 * pmm);
        for l in am..=l_max {
            let plm = match l - am {
                0 => pmm,
                1 => p1,
                _ => {
                    let pll = (x * (2 * l - 1) as f64 * p1 - (l + am - 1) as f64 * p0) / (l - am) as f64;
                    p0 = p1;
                    p1 = pll;
                    pll
                }
            };
            let norm = norms.map_or_else(|| ylm_norm(l, am), |t| t[l * (l + 1) / 2 + am]);
            let p = norm * plm;
            // (l, m) sits at l² + l + m
            if am == 0 {
                out[l * l + l] = p * cs;
            } else {
                out[l * l + l + am] = std::f64::consts::SQRT_2 * (p * cs);
                out[l * l + l - am] = std::f64::consts::SQRT_2 * (p * sn);
            }
        }
    }
    out
}

/// Σ coef_i Y_i with the harmonics `y` of [`real_ylm_all`] (summed in (l, m) order).
fn shape_from(coef: &[f64], y: &[f64]) -> f64 {
    let mut v = 0.0;
    for (c, yi) in coef.iter().zip(y) {
        v += c * yi;
    }
    v
}

pub fn shape(coef: &[f64], l_max: usize, theta: f64, phi: f64) -> f64 {
    shape_from(coef, &real_ylm_all(l_max, theta, phi))
}

