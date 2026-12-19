//! Isentropic slices of a tabulated equation of state (roadmap 0.10): the pressure p(ρ) and the energy density
//! e(ρ) = ρ(1 + ε) along a constant specific entropy s and a constant electron fraction Y_e, for hot stars in
//! hydrostatic equilibrium ([`crate::hydro::fluid3d::Tov::solve_isentrope`]).
//!
//! **Why.** Hot equilibria are built at fixed s and Y_e rather than at fixed T: the specific entropy is what fast
//! assembly and convection make uniform. Cheong & Rosswog (2026, arXiv:2612.07422, sec. 2 and 3.1) build such
//! stars with the SFHo table (Steiner, Hempel & Fischer 2013) at Y_e = 0.05 and 0.10, the entropy fixed by the
//! central density and temperature, s = s(ρ_c, T_c, Y_e); their sequences are the test of this module
//! (`tests::sfho_hot_stars`).
//!
//! **How.** At each density of a grid uniform in ln ρ (n nodes from ρ_min to ρ_max), T from s by the table's exact
//! inversion ([`Table::y_of_entropy`]: s is piecewise linear in ln T at fixed ρ, Y_e), then p and ε from the table
//! at (ρ, T, Y_e). Between the grid's nodes, ln p, ln e and ln T are linear in ln ρ; the inverse ρ(p) is the same
//! piecewise-linear curve read the other way (binary search in ln p). p must increase with ρ along the slice (it does
//! wherever c_s² > 0); where the interpolated table does not (seen near its lowest temperature), the slice starts above
//! the highest such density, and a slice that fails in the upper half of its grid is refused.
//!
//! **The low-density end.** Along an isentrope T falls with ρ; the slice ends where it reaches the table's lowest
//! temperature ([`Isentrope::lowest_density`]; SFHo, T_min = 0.1 MeV: 2 × 10⁷ to 7 × 10⁸ g/cm³ for the stars of the
//! test). A hot star's pressure does not vanish inside a table, so its surface is a choice: the slice's lowest density
//! or a higher one ([`crate::hydro::fluid3d::Tov::solve_isentrope`]).

#![allow(clippy::neg_cmp_op_on_partial_ord)] // !(a > b) keeps NaN on the safe side

use super::tabulated::Table;
use super::{exp, ln};

/// An isentropic, constant-Y_e slice of a table (code units: G = c = M_sun = 1; T in MeV).
#[derive(Clone, Debug)]
pub struct Isentrope {
    /// The specific entropy, k_B per baryon.
    pub s: f64,
    pub ye: f64,
    /// The table's source.
    pub source: String,
    /// ln ρ at the grid's nodes (uniform), and ln p, ln e, ln T there.
    x: Vec<f64>,
    lnp: Vec<f64>,
    lne: Vec<f64>,
    lnt: Vec<f64>,
}

impl Isentrope {
    /// The slice at entropy `s` (k_B/baryon) and electron fraction `ye` on `n` densities from `rho_min` to `rho_max`
    /// (code units; within the table's densities).
    pub fn new(table: &Table, s: f64, ye: f64, rho_min: f64, rho_max: f64, n: usize) -> Result<Self, String> {
        if !table.has_entropy() {
            return Err(format!("{}: the table has no entropy (dataset `entropy`)", table.source));
        }
        let [(r0, r1), _, (y0, y1)] = table.ranges();
        if !(rho_min >= r0 * (1.0 - 1e-12) && rho_max <= r1 * (1.0 + 1e-12) && rho_min < rho_max && n >= 2) {
            return Err(format!("{}: isentrope densities {rho_min:e} to {rho_max:e} (n = {n}) outside the table's {r0:e} to {r1:e}", table.source));
        }
        if !(ye >= y0 && ye <= y1) {
            return Err(format!("{}: Ye = {ye} outside the table's {y0} to {y1}", table.source));
        }
        let (a, b) = (ln(rho_min), ln(rho_max));
        let x: Vec<f64> = (0..n).map(|i| if i == n - 1 { b } else { a + (b - a) * i as f64 / (n - 1) as f64 }).collect();
        let (mut lnp, mut lne, mut lnt) = (Vec::with_capacity(n), Vec::with_capacity(n), Vec::with_capacity(n));
        let [_, (t0, t1), _] = table.ranges();
        for &xi in &x {
            let rho = exp(xi);
            let y = table.y_of_entropy(rho, s, ye);
            if (y <= ln(t0) + 1e-12 || y >= ln(t1) - 1e-12) && (table.entropy_at(rho, y, ye) - s).abs() > 1e-9 * s.abs().max(1.0) {
                return Err(format!("{}: s = {s} at Ye = {ye} is outside the table's temperatures at rho = {:e} g/cm^3", table.source, rho * super::DENSITY_UNIT_CGS));
            }
            let p = table.pressure_at(rho, y, ye);
            let e = rho * (1.0 + table.eps_at(rho, y, ye));
            lnp.push(ln(p));
            lne.push(ln(e));
            lnt.push(y);
        }
        // near the table's lowest temperature the interpolated p can stop rising with ρ along a slice (SFHo, s ≈ 7.9
        // at Y_e = 0.05, near 10⁷ g/cm³): the slice then starts above the highest such density (its star's surface
        // is there); refused if that leaves less than the upper half of the grid
        let mut x = x;
        if let Some(i) = lnp.windows(2).rposition(|w| !(w[1] > w[0])) {
            if i + 1 > n / 2 {
                return Err(format!("{}: p does not increase with rho along s = {s}, Ye = {ye} near {:e} g/cm^3", table.source, exp(x[i]) * super::DENSITY_UNIT_CGS));
            }
            for v in [&mut x, &mut lnp, &mut lne, &mut lnt] {
                v.drain(..=i);
            }
        }
        Ok(Self { s, ye, source: table.source.clone(), x, lnp, lne, lnt })
    }

    /// The slice through the centre of a star: s = s(ρ_c, T_c, Y_e) of the table, on `n` densities from `rho_min`
    /// (raised to [`Isentrope::lowest_density`] if it is below) to ρ_c (code units, T_c in MeV).
    pub fn through(table: &Table, rho_c: f64, t_c: f64, ye: f64, rho_min: f64, n: usize) -> Result<Self, String> {
        if !table.has_entropy() {
            return Err(format!("{}: the table has no entropy (dataset `entropy`)", table.source));
        }
        let s = table.entropy_at(rho_c, ln(t_c), ye);
        Self::new(table, s, ye, rho_min.max(Self::lowest_density(table, s, ye)), rho_c, n)
    }

    /// The lowest density at which the slice of entropy `s` and electron fraction `ye` is still inside the table's
    /// temperatures: along an isentrope T falls with ρ, and below this density it would lie under the table's lowest
    /// temperature (SFHo: 0.1 MeV). s(ρ, T_min, Y_e) need not fall monotonically with ρ, so the table's density
    /// nodes are walked down from the top to the first one outside, then bisection in ln ρ between it and the node
    /// above; the table's lowest density if the slice reaches it, its highest if no density is inside.
    pub fn lowest_density(table: &Table, s: f64, ye: f64) -> f64 {
        let [(r0, r1), (t0, _), _] = table.ranges();
        let y0 = ln(t0);
        let above = |x: f64| table.entropy_at(exp(x), y0, ye) <= s; // inside the table at ln ρ = x
        let (a, b, n) = (ln(r0), ln(r1), table.nr);
        let node = |i: usize| a + (b - a) * i as f64 / (n - 1) as f64;
        if !above(b) {
            return r1;
        }
        let Some(i) = (0..n - 1).rev().find(|&i| !above(node(i))) else { return r0 };
        let (mut lo, mut hi) = (node(i), node(i + 1));
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if above(mid) {
                hi = mid;
            } else {
                lo = mid;
            }
            if hi - lo < 1e-13 {
                break;
            }
        }
        exp(hi)
    }

    /// The interval and fraction of ln ρ = `xv` on the grid (clamped).
    fn at_x(&self, xv: f64) -> (usize, f64) {
        let n = self.x.len();
        let (a, b) = (self.x[0], self.x[n - 1]);
        let xv = xv.max(a).min(b);
        let i = (((xv - a) / (b - a) * (n - 1) as f64).floor() as usize).min(n - 2);
        (i, (xv - self.x[i]) / (self.x[i + 1] - self.x[i]))
    }

    /// The interval and fraction of ln p = `lp` (clamped).
    fn at_lnp(&self, lp: f64) -> (usize, f64) {
        let n = self.lnp.len();
        let lp = lp.max(self.lnp[0]).min(self.lnp[n - 1]);
        let i = self.lnp.partition_point(|v| *v <= lp).clamp(1, n - 1) - 1;
        (i, (lp - self.lnp[i]) / (self.lnp[i + 1] - self.lnp[i]))
    }

    fn lerp(v: &[f64], (i, f): (usize, f64)) -> f64 {
        v[i] + f * (v[i + 1] - v[i])
    }

    /// The lowest and the highest density of the slice.
    pub fn rho_range(&self) -> (f64, f64) {
        (exp(self.x[0]), exp(self.x[self.x.len() - 1]))
    }

    /// p at density ρ (clamped to the slice's densities).
    pub fn pressure(&self, rho: f64) -> f64 {
        exp(Self::lerp(&self.lnp, self.at_x(ln(rho))))
    }

    /// The temperature (MeV) at density ρ.
    pub fn temperature(&self, rho: f64) -> f64 {
        exp(Self::lerp(&self.lnt, self.at_x(ln(rho))))
    }

    /// The total energy density e = ρ(1 + ε) at density ρ.
    pub fn energy_density(&self, rho: f64) -> f64 {
        exp(Self::lerp(&self.lne, self.at_x(ln(rho))))
    }

    /// The density at pressure p (clamped to the slice).
    pub fn rho_of_p(&self, p: f64) -> f64 {
        exp(Self::lerp(&self.x, self.at_lnp(Table::ln_pos(p))))
    }

    /// The total energy density at pressure p.
    pub fn energy_density_of_p(&self, p: f64) -> f64 {
        exp(Self::lerp(&self.lne, self.at_lnp(Table::ln_pos(p))))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hydro::eos::tabulated::{Table, ideal_gas};
    use crate::hydro::eos::{DENSITY_UNIT_CGS, LENGTH_UNIT_CGS};
    use crate::hydro::fluid3d::Tov;
    use std::sync::Arc;

    /// The ideal-gas table (p = (Γ − 1) ρ ε, ε = a T e^{Y_e}) with the entropy of an ideal gas,
    /// s = ln(T^{1/(Γ−1)}/ρ) + 3 (linear in ln ρ and ln T, so interpolated exactly): along s, Y_e it is the polytrope
    /// p = K ρ^Γ with K = (Γ − 1) a e^{Y_e} T₁, where T₁ = e^{(Γ−1)(s − 3)} is T at ρ = 1. The isentropic star must be
    /// the polytrope's TOV star.
    #[test]
    fn ideal_gas_isentrope_is_a_polytrope() {
        let (g, a) = (2.0, 1e-2);
        let t = ideal_gas(g, a, [61, 41, 7]).with_entropy(move |rho, temp, _ye| (temp.powf(1.0 / (g - 1.0)) / rho).ln() + 3.0);
        assert!(t.has_entropy());
        // round trip of the entropy and its inversion between nodes
        for &(rho, temp, ye) in &[(3.3e-9, 0.37, 0.11), (1.7e-3, 42.0, 0.5), (2.2e-12, 2.1e-3, 0.02)] {
            let s = t.entropy_at(rho, f64::ln(temp), ye);
            assert!((s - ((temp / rho).ln() + 3.0)).abs() < 1e-12, "s = {s}");
            assert!((t.y_of_entropy(rho, s, ye).exp() / temp - 1.0).abs() < 1e-12);
        }
        // the slice through ρ_c = 1.28 × 10⁻³ with T_c chosen so that K = 100 (the classic Γ = 2 star, M ≈ 1.4)
        let (ye, rho_c, k) = (0.1, 1.28e-3f64, 100.0);
        let t_c = k * rho_c.powf(g - 1.0) / ((g - 1.0) * a * f64::exp(ye));
        // T ∝ ρ along the slice: the table's lowest temperature (10⁻³ MeV) is reached at ρ ≈ 1.1 × 10⁻⁷, so the slice
        // starts at 2 × 10⁻⁷ and the star ends there (p = K ρ² = 4 × 10⁻¹²; the polytrope's at 10⁻¹⁴ p_c): the radii
        // differ by about 10⁻³
        let ise = Isentrope::through(&t, rho_c, t_c, ye, 2e-7, 4001).unwrap();
        for rho in [2.5e-7, 3e-6, 1e-4, 1e-3] {
            assert!((ise.pressure(rho) / (k * rho * rho) - 1.0).abs() < 1e-11);
            assert!((ise.rho_of_p(k * rho * rho) / rho - 1.0).abs() < 1e-11);
        }
        let hot = Tov::solve_isentrope(Arc::new(ise), rho_c, 0.0, 1e-4);
        let poly = Tov::solve(k, g, rho_c);
        println!("isentropic star of the ideal-gas table: M = {:.8}, M_rest = {:.8}, R = {:.6}; polytrope: {:.8}, {:.8}, {:.6}", hot.mass, hot.rest_mass, hot.radius, poly.mass, poly.rest_mass, poly.radius);
        // e = ρ + p/(Γ − 1) is not linear in ln ρ: the slice's interpolation of ln e on 4001 nodes costs ~10⁻⁷
        assert!((hot.mass / poly.mass - 1.0).abs() < 1e-6);
        assert!((hot.rest_mass / poly.rest_mass - 1.0).abs() < 1e-6);
        assert!((hot.radius - poly.radius).abs() < 5e-3);
        // the slice's star through the stellarcollapse layout: written, read back, the same entropy
        let dir = std::env::temp_dir().join(format!("nr_isentrope_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("ideal.h5");
        t.write_stellarcollapse(&path, 0.0).unwrap();
        let r = Table::read(&path, 1e-3).unwrap();
        std::fs::remove_dir_all(&dir).ok();
        assert!(r.has_entropy());
        let (rho, y, ye) = (4.4e-6, f64::ln(3.0), 0.3);
        assert!((r.entropy_at(rho, y, ye) - t.entropy_at(rho, y, ye)).abs() < 1e-10);
        // no entropy: refused
        assert!(Isentrope::through(&ideal_gas(g, a, [5, 5, 3]), 1e-3, 1.0, 0.1, 1e-13, 10).is_err());
    }

    /// Cheong & Rosswog 2026 (arXiv:2612.07422), sec. 3.1, Fig. 1 and the legend of Fig. 3: TOV stars of the SFHo
    /// table at constant entropy s = s(ρ_c, T_c, Y_e) and uniform Y_e. The paper's numbers (ρ_c = 10¹¹ g/cm³,
    /// Y_e = 0.05): rest masses M_b = 0.25, 0.43, 0.61, 0.75, 0.80, 0.86, 1.00, 1.32, 1.48, 1.64, 2.53, 3.86 M_sun at
    /// T_c = 1.0, 1.4, 1.6, 1.8, 1.9, 2.0, 2.2, 2.6, 2.8, 3.0, 4.0, 5.0 MeV; the smallest rest mass of their scan
    /// (ρ_c = 10¹⁰, 10¹¹; Y_e = 0.05, 0.10; T_c from 1 to 5 MeV) ≈ 0.254 M_sun; at T_c = 2.6 MeV R ≈ 387 km and
    /// M_rest = 1.3244 M_sun. The paper does not state its surface; ours is where ρ falls to `NR_HOT_SURFACE` g/cm³
    /// or where the slice reaches the table's lowest temperature (0.1 MeV), whichever density is higher (default: the
    /// latter, 2 × 10⁷ to 7 × 10⁸ g/cm³ here). Results of 17 Dec 2026: the twelve rest masses within 0.5 % of the
    /// paper's two digits except at T_c = 1.0 MeV (0.2601 against 0.25); the scan's smallest 0.2601 M_sun at
    /// ρ_c = 10¹¹, Y_e = 0.05, T_c = 1.0 MeV (paper 0.254, 2.4 % above); at T_c = 2.6 MeV 1.3264 M_sun and 400.5 km
    /// (with `NR_HOT_SURFACE=2e8`: 1.3250 M_sun, 388.4 km, close to the paper's 1.3244 and 387 km).
    ///
    /// `NR_EOS_TABLE=/path/Hempel_SFHoEOS_rho222_temp180_ye60_version_1.1_20120817.h5 cargo test --release -p
    /// numerical-relativity --lib sfho_hot_stars -- --ignored --nocapture`
    #[test]
    #[ignore = "needs the SFHo table of stellarcollapse.org: NR_EOS_TABLE=path"]
    fn sfho_hot_stars() {
        let Ok(path) = std::env::var("NR_EOS_TABLE") else { return };
        let t = crate::hydro::eos::tabulated::load(std::path::Path::new(&path), 0.01).unwrap();
        let [(r0, _), _, _] = t.ranges();
        let surf: f64 = std::env::var("NR_HOT_SURFACE").ok().and_then(|v| v.parse().ok()).map(|v: f64| v / DENSITY_UNIT_CGS).unwrap_or(r0);
        let km = LENGTH_UNIT_CGS / 1e5;
        let star = |rho_c_cgs: f64, t_c: f64, ye: f64, surface: f64, dr: f64| {
            let rho_c = rho_c_cgs / DENSITY_UNIT_CGS;
            let ise = Isentrope::through(t, rho_c, t_c, ye, r0, 6001).unwrap();
            let s = ise.s;
            (s, Tov::solve_isentrope(Arc::new(ise), rho_c, surface, dr))
        };
        let dr = 0.02; // 30 m; the convergence check below halves it
        println!("surface at rho = {:.3e} g/cm^3 or where the slice reaches the table's lowest temperature, if higher (table minimum {:.3e})", surf * DENSITY_UNIT_CGS, r0 * DENSITY_UNIT_CGS);
        let paper = [(1.0, 0.25), (1.4, 0.43), (1.6, 0.61), (1.8, 0.75), (1.9, 0.80), (2.0, 0.86), (2.2, 1.00), (2.6, 1.32), (2.8, 1.48), (3.0, 1.64), (4.0, 2.53), (5.0, 3.86)];
        println!("rho_c = 1e11 g/cm^3, Ye = 0.05 (paper: Fig. 3 legend)");
        println!("  T_c [MeV]  s [kB/baryon]  M_rest [M_sun]  paper  M_grav [M_sun]  R [km]  rho_surface [g/cm^3]  M_rest, R (surface 1e5 g/cm^3)");
        let mut worst = 0.0f64;
        for &(t_c, m_paper) in &paper {
            let (s, st) = star(1e11, t_c, 0.05, surf, dr);
            let (_, st5) = star(1e11, t_c, 0.05, 1e5 / DENSITY_UNIT_CGS, dr);
            let rs = st.isentrope.as_ref().unwrap().rho_range().0.max(surf) * DENSITY_UNIT_CGS;
            println!("  {t_c:9.2}  {s:13.4}  {:14.4}  {m_paper:5.2}  {:14.4}  {:6.1}  {rs:20.3e}  {:.4}, {:.1}", st.rest_mass, st.mass, st.radius * km, st5.rest_mass, st5.radius * km);
            worst = worst.max((st.rest_mass - m_paper).abs() / m_paper);
        }
        println!("largest relative difference from the paper's two-digit masses: {worst:.3}");
        let mut min = (f64::INFINITY, 0.0, 0.0, 0.0);
        println!("the scan of Fig. 1 (T_c from 1 to 5 MeV in steps of 0.1)");
        for &ye in &[0.05, 0.10] {
            for &rho_c in &[1e10, 1e11] {
                let mut row = Vec::new();
                for i in 0..=40 {
                    let t_c = 1.0 + 0.1 * i as f64;
                    let (_, st) = star(rho_c, t_c, ye, surf, dr);
                    if st.rest_mass < min.0 {
                        min = (st.rest_mass, rho_c, ye, t_c);
                    }
                    if i % 10 == 0 {
                        row.push(format!("T_c {t_c:.0}: {:.3} M_sun, {:.0} km", st.rest_mass, st.radius * km));
                    }
                }
                println!("  Ye {ye:.2}, rho_c {rho_c:.0e}: {}", row.join("; "));
            }
        }
        println!("smallest rest mass of the scan: {:.4} M_sun at rho_c = {:.0e} g/cm^3, Ye = {:.2}, T_c = {:.1} MeV (paper: about 0.254)", min.0, min.1, min.2, min.3);
        let (_, a) = star(1e11, 2.6, 0.05, surf, dr);
        let (_, b) = star(1e11, 2.6, 0.05, surf, dr / 2.0);
        println!("T_c = 2.6 MeV: M_rest = {:.4} M_sun, R = {:.1} km (paper: 1.3244, 387); dr halved: {:.4}, {:.1} km", a.rest_mass, a.radius * km, b.rest_mass, b.radius * km);
        assert!((b.rest_mass / a.rest_mass - 1.0).abs() < 1e-3);
        assert!((min.0 - 0.254).abs() < 0.03, "smallest rest mass {} against the paper's 0.254", min.0);
        assert!(worst < 0.1);
    }
}
