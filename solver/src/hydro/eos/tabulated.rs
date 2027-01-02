//! Tabulated nuclear equations of state: pressure and energy as functions of the rest-mass density
//! ρ, the temperature T and the electron fraction Y_e, read from the tables of stellarcollapse.org (O'Connor & Ott
//! 2010, Class. Quantum Grav. 27, 114103, arXiv:0912.2393) or built from closed forms (tests).
//!
//! **The file.** An HDF5 file with the integer scalars `pointsrho`, `pointstemp`, `pointsye`, the axes `logrho`
//! (log₁₀ ρ in g/cm³), `logtemp` (log₁₀ T in MeV), `ye`, the scalar `energy_shift` (erg/g) and three-dimensional
//! arrays of the same flat layout, index i_ρ + n_ρ (i_T + n_T i_Ye) (ρ fastest): `logpress` (log₁₀ p in dyn/cm²),
//! `logenergy` (log₁₀(ε + energy_shift), ε in erg/g), `dpdrhoe` (∂p/∂ρ at fixed ε, cm²/s²), `dpderho` (∂p/∂ε at
//! fixed ρ, g/cm³) and the chemical potentials `mu_e`, `mu_p`, `mu_n` (MeV). The layout, the units and the names are
//! those read by GRHayL's reader (`NRPyEOS_stellarcollapse.c`, `NRPyEOS_stellarcollapse_to_ghl.c`, github.com/GRHayL,
//! the tabulated-EOS support of IllinoisGRMHD, Werneck et al. 2023, Phys. Rev. D 107, 044037, arXiv:2208.14487),
//! the code family of the frontier reproduction's reference (Wen et al. 2026, arXiv:2605.30548, sec. II.1). The axes are uniform.
//! β-equilibrium uses μ_e + μ_p − μ_n (stellarcollapse.org's note: the `munu` column carries a shift in the LS
//! tables' high-density region; μ_ν = μ_e + μ_p − μ_n is what the note prescribes).
//!
//! **Units.** Everything is converted once, when the table is read, to G = c = M_sun = 1 (ρ and p/c² in units of
//! [`DENSITY_UNIT_CGS`], ε in units of c²) with natural logarithms: x = ln ρ, y = ln(T/MeV), z = Y_e; the stored
//! quantities are ln p, ln(ε + shift), χ = ∂p/∂ρ|_ε and κ = ∂p/∂ε|_ρ. The temperature stays in MeV.
//!
//! **Interpolation** (as GRHayL's `NRPyEOS_linterp_one`, Wen et al.'s code family): trilinear in (ln ρ, ln T, Y_e),
//! of ln p and ln(ε + shift) (exponentiated after) and of χ, κ. Written as linear in (ln ρ, Y_e) at the two
//! temperature nodes about T, then linear in ln T between them, so that at fixed (ρ, Y_e) every quantity is a
//! piecewise linear function of ln T with its corners at the table's temperatures.
//!
//! **Temperature from p or ε** (the inversion every step needs). Because the interpolant is piecewise linear in ln T,
//! it is inverted exactly (to round-off) without iterating on a tolerance: bisection over the temperature nodes for
//! the interval that holds the target (n_T values, about 8 halvings for 136 temperatures), then the linear solve
//! in that interval. Deterministic and bracketed: the same operations on the GPU give the same bits
//! (`gpu/src/eos.cu`). GRHayL's `NRPyEOS_findtemp_from_any` iterates Newton steps with a bisection fallback to a
//! tolerance instead; Werneck et al. (sec. II.1) report bisection to be the robust choice in degenerate matter.
//!
//! **Bounds.** ρ, T and Y_e outside the table are clamped to its edges (the value at the nearest edge: constant
//! extrapolation). A target ε or p below the table's lowest temperature gives T_min (as GRHayL's reader, which
//! returns the lowest temperature when the energy lies below it), above its highest T_max. Run files refuse an
//! atmosphere density below the table's lowest density and central densities above its highest
//! ([`crate::run::runfile`]).
//!
//! **Sound speed.** c_s² h = χ + p κ/ρ² (the relation of [`crate::hydro::eos`]'s module notes), from the interpolated χ, κ.
//!
//! **β-equilibrium cold slice** (initial data). At the temperature T_cold (Wen et al. 2026: "a constant temperature
//! (T = 0.01 MeV), β-equilibrated slice"), at each density node the Y_e where μ_ν = μ_e + μ_p − μ_n = 0: the first
//! sign change along the Y_e nodes, solved linearly between them (as GRHayL's
//! `NRPyEOS_tabulated_compute_Ye_of_rho_beq_constant_T`, which takes the secant zero of the first sign change); no
//! sign change: the Y_e node of smallest |μ_ν|. Between density nodes Y_e^β is linear in ln ρ. The cold pressure is
//! p(ρ, T_cold, Y_e^β(ρ)); its inverse by bisection in ln ρ.

#![allow(clippy::needless_range_loop, clippy::neg_cmp_op_on_partial_ord)] // index loops over the table's axes; !(a > b) keeps NaN on the safe side

use super::{exp, ln, C_CGS, DENSITY_UNIT_CGS};

/// Quantities per table node: ln p, ln(ε + shift), χ = ∂p/∂ρ|_ε, κ = ∂p/∂ε|_ρ.
pub const NQ: usize = 4;
pub const Q_LNP: usize = 0;
pub const Q_LNE: usize = 1;
pub const Q_CHI: usize = 2;
pub const Q_KAPPA: usize = 3;

/// Layout of [`Table::data`], the array the GPU reads (`gpu/src/eos.cu`, `EOS_TB_*`): a header of [`HEADER`] values
/// (n_ρ, n_T, n_Ye, then for x, y, z the first value, the inverse spacing and the last value, the energy shift, y of
/// T_cold), the axes x[n_ρ], y[n_T], z[n_Ye], the node values (NQ per node, index NQ (i + n_ρ (j + n_T k)) + q), and
/// Y_e^β at the density nodes.
pub const HEADER: usize = 16;
pub const H_NR: usize = 0;
pub const H_NT: usize = 1;
pub const H_NY: usize = 2;
pub const H_X0: usize = 3;
pub const H_DXI: usize = 4;
pub const H_XL: usize = 5;
pub const H_Y0: usize = 6;
pub const H_DYI: usize = 7;
pub const H_YL: usize = 8;
pub const H_Z0: usize = 9;
pub const H_DZI: usize = 10;
pub const H_ZL: usize = 11;
pub const H_SHIFT: usize = 12;
pub const H_YCOLD: usize = 13;
/// The offset in [`Table::data`] of the composition block ([`NC`] values per node: μ_e, μ_p, μ_n in MeV, the
/// free-neutron and free-proton mass fractions X_n, X_p; index NC (i + n_ρ (j + n_T k)) + c), for the neutrino
/// leakage ([`crate::hydro::neutrinos`]).
pub const H_COMP: usize = 14;

/// Composition values per node: μ_e, μ_p, μ_n (MeV), X_n, X_p.
pub const NC: usize = 5;
pub const C_MU_E: usize = 0;
pub const C_MU_P: usize = 1;
pub const C_MU_N: usize = 2;
pub const C_XN: usize = 3;
pub const C_XP: usize = 4;

/// ln 10 (for the tables' log₁₀).
const LN10: f64 = std::f64::consts::LN_10;

/// A loaded table (G = c = M_sun = 1, natural logarithms; see the module notes).
pub struct Table {
    /// Header, axes, node values and Y_e^β ([`HEADER`]): uploaded to the GPU as it is.
    pub data: Vec<f64>,
    pub nr: usize,
    pub nt: usize,
    pub ny: usize,
    /// μ_ν = μ_e + μ_p − μ_n in MeV at the nodes (processor only: β-equilibrium).
    mu: Vec<f64>,
    /// Where it came from (a path, or a description).
    pub source: String,
    /// The temperature of the cold slice, MeV.
    pub t_cold: f64,
    /// The specific entropy s in k_B per baryon at the nodes (processor only: isentropic stars,
    /// [`crate::hydro::eos::isentrope`]); empty if the table has none.
    entropy: Vec<f64>,
    /// The density nodes at which μ_ν(Y_e) has no zero in the table: how many, the lowest and the highest.
    no_root: Option<(usize, usize, usize)>,
}

impl std::fmt::Debug for Table {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "Table({}, {}x{}x{}, T_cold = {} MeV)", self.source, self.nr, self.nt, self.ny, self.t_cold)
    }
}

/// a + f (b − a) (`eos_lerp` on the GPU).
#[inline]
pub fn lerp(a: f64, b: f64, f: f64) -> f64 {
    a + f * (b - a)
}

/// The values of one node from closed forms, for [`Table::from_fn`]: p, ε (code units), χ, κ, μ_ν (MeV).
pub struct NodeValues {
    pub p: f64,
    pub eps: f64,
    pub chi: f64,
    pub kappa: f64,
    pub mu_nu: f64,
}

impl Table {
    /// A table on the uniform axes ln ρ ∈ [x0, xl] (n_ρ nodes, ρ in code units), ln(T/MeV) ∈ [y0, yl] (n_T), Y_e ∈
    /// [z0, zl] (n_Ye), with node values from `f(ρ, T, Y_e)` and the energy shift `shift` (code units: ln(ε + shift)
    /// is stored, so ε + shift must be positive), the cold slice at `t_cold` MeV.
    #[allow(clippy::too_many_arguments)]
    pub fn from_fn(axes: [(f64, f64, usize); 3], shift: f64, t_cold: f64, source: &str, f: impl Fn(f64, f64, f64) -> NodeValues) -> Result<Self, String> {
        let axis = |(a, b, n): (f64, f64, usize)| -> Vec<f64> { (0..n).map(|i| a + (b - a) * i as f64 / (n - 1) as f64).collect() };
        let (xs, ys, zs) = (axis(axes[0]), axis(axes[1]), axis(axes[2]));
        let (nr, nt, ny) = (xs.len(), ys.len(), zs.len());
        let mut q = vec![0.0; NQ * nr * nt * ny];
        let mut mu = vec![0.0; nr * nt * ny];
        for k in 0..ny {
            for j in 0..nt {
                for i in 0..nr {
                    let v = f(xs[i].exp(), ys[j].exp(), zs[k]);
                    let n = i + nr * (j + nt * k);
                    if !(v.p > 0.0 && v.eps + shift > 0.0) {
                        return Err(format!("{source}: p = {:e} and eps + shift = {:e} must be positive (node {i}, {j}, {k})", v.p, v.eps + shift));
                    }
                    q[NQ * n + Q_LNP] = v.p.ln();
                    q[NQ * n + Q_LNE] = (v.eps + shift).ln();
                    q[NQ * n + Q_CHI] = v.chi;
                    q[NQ * n + Q_KAPPA] = v.kappa;
                    mu[n] = v.mu_nu;
                }
            }
        }
        Self::assemble(xs, ys, zs, q, mu, None, shift, t_cold, source)
    }

    /// `comp`: the composition block ([`NC`] per node); `None`: μ_e = μ_ν, μ_p = μ_n = 0, X_n = 1 − Y_e, X_p = Y_e
    /// (synthetic tables; [`Table::set_composition`] replaces it).
    #[allow(clippy::too_many_arguments)]
    fn assemble(xs: Vec<f64>, ys: Vec<f64>, zs: Vec<f64>, q: Vec<f64>, mu: Vec<f64>, comp: Option<Vec<f64>>, shift: f64, t_cold: f64, source: &str) -> Result<Self, String> {
        let (nr, nt, ny) = (xs.len(), ys.len(), zs.len());
        if nr < 2 || nt < 2 || ny < 2 {
            return Err(format!("{source}: a table needs at least two nodes per axis (got {nr} x {nt} x {ny})"));
        }
        for (name, a) in [("density", &xs), ("temperature", &ys), ("Ye", &zs)] {
            if a.windows(2).any(|w| !(w[1] > w[0])) {
                return Err(format!("{source}: the {name} axis must increase"));
            }
            let d = (a[a.len() - 1] - a[0]) / (a.len() - 1) as f64;
            if a.iter().enumerate().any(|(i, v)| (v - (a[0] + d * i as f64)).abs() > 1e-6 * d) {
                return Err(format!("{source}: the {name} axis is not uniform (the interpolation assumes uniform spacing)"));
            }
        }
        let mut data = vec![0.0; HEADER];
        data[H_NR] = nr as f64;
        data[H_NT] = nt as f64;
        data[H_NY] = ny as f64;
        for (h, a) in [(H_X0, &xs), (H_Y0, &ys), (H_Z0, &zs)] {
            data[h] = a[0];
            data[h + 1] = (a.len() - 1) as f64 / (a[a.len() - 1] - a[0]);
            data[h + 2] = a[a.len() - 1];
        }
        data[H_SHIFT] = shift;
        let tc = t_cold.ln().max(ys[0]).min(ys[nt - 1]);
        data[H_YCOLD] = tc;
        data.extend_from_slice(&xs);
        data.extend_from_slice(&ys);
        data.extend_from_slice(&zs);
        data.extend_from_slice(&q);
        data.extend(std::iter::repeat_n(0.0, nr));
        data[H_COMP] = data.len() as f64;
        match comp {
            Some(c) => data.extend_from_slice(&c),
            None => {
                for k in 0..ny {
                    for j in 0..nt {
                        for i in 0..nr {
                            let n = i + nr * (j + nt * k);
                            data.extend_from_slice(&[mu[n], 0.0, 0.0, 1.0 - zs[k], zs[k]]);
                        }
                    }
                }
            }
        }
        let mut t = Self { data, nr, nt, ny, mu, source: source.to_string(), t_cold: tc.exp(), entropy: Vec::new(), no_root: None };
        t.beta_equilibrium();
        Ok(t)
    }

    /// Read a stellarcollapse.org table (HDF5; the module notes), the cold slice at `t_cold` MeV.
    /// An error is a [`crate::Error::Eos`].
    pub fn read(path: &std::path::Path, t_cold: f64) -> crate::Result<Self> {
        Self::read_s(path, t_cold).map_err(crate::Error::eos)
    }

    fn read_s(path: &std::path::Path, t_cold: f64) -> Result<Self, String> {
        let src = path.display().to_string();
        let f = hdf5_pure::File::open(path).map_err(|e| format!("{src}: HDF5: {e}"))?;
        let ds = |name: &str| f.dataset(name).map_err(|e| format!("{src}: dataset {name}: {e}"));
        let int = |name: &str| -> Result<usize, String> {
            let d = ds(name)?;
            let v = d.read_i32().map(|v| v.first().map(|x| *x as i64)).or_else(|_| d.read_i64().map(|v| v.first().copied())).map_err(|e| format!("{src}: {name}: {e}"))?;
            v.filter(|n| *n >= 2).map(|n| n as usize).ok_or(format!("{src}: {name} must be at least 2"))
        };
        let dbl = |name: &str| -> Result<Vec<f64>, String> { ds(name)?.read_f64().map_err(|e| format!("{src}: {name}: {e}")) };
        let (nr, nt, ny) = (int("pointsrho")?, int("pointstemp")?, int("pointsye")?);
        let n = nr * nt * ny;
        let sized = |name: &str, len: usize| -> Result<Vec<f64>, String> {
            let v = dbl(name)?;
            if v.len() != len {
                return Err(format!("{src}: {name} has {} values, expected {len}", v.len()));
            }
            if let Some(i) = v.iter().position(|x| !x.is_finite()) {
                let many = v.iter().filter(|x| !x.is_finite()).count();
                return Err(format!("{src}: the table is damaged: {many} of the {len} values of {name} are not numbers or infinite, the first at index {i}. Download or convert the table again"));
            }
            // (Y_e, T, ρ), the density running fastest
            let shape = ds(name)?.shape().map_err(|e| format!("{src}: {name}: {e}"))?;
            if shape.len() == 3 && shape != [ny as u64, nt as u64, nr as u64] {
                return Err(format!("{src}: {name} has the shape {shape:?}, and a table in the layout of stellarcollapse.org has [{ny}, {nt}, {nr}] (electron fraction, temperature, density): convert the table again with its axes in this order"));
            }
            Ok(v)
        };
        let (lr, lt, ye) = (sized("logrho", nr)?, sized("logtemp", nt)?, sized("ye", ny)?);
        let shift_cgs = *dbl("energy_shift")?.first().ok_or(format!("{src}: energy_shift is empty"))?;
        if !shift_cgs.is_finite() {
            return Err(format!("{src}: the table is damaged: energy_shift is {shift_cgs}. Download or convert the table again"));
        }
        let (lp, le) = (sized("logpress", n)?, sized("logenergy", n)?);
        let (dpdrhoe, dpderho) = (sized("dpdrhoe", n)?, sized("dpderho", n)?);
        let (mue, mup, mun) = (sized("mu_e", n)?, sized("mu_p", n)?, sized("mu_n", n)?);
        let c2 = C_CGS * C_CGS;
        let ln_rho_unit = DENSITY_UNIT_CGS.ln();
        let ln_p_unit = (DENSITY_UNIT_CGS * c2).ln();
        let ln_c2 = c2.ln();
        let xs: Vec<f64> = lr.iter().map(|v| v * LN10 - ln_rho_unit).collect();
        let ys: Vec<f64> = lt.iter().map(|v| v * LN10).collect();
        let mut q = vec![0.0; NQ * n];
        for i in 0..n {
            q[NQ * i + Q_LNP] = lp[i] * LN10 - ln_p_unit;
            q[NQ * i + Q_LNE] = le[i] * LN10 - ln_c2;
            q[NQ * i + Q_CHI] = dpdrhoe[i] / c2;
            q[NQ * i + Q_KAPPA] = dpderho[i] / DENSITY_UNIT_CGS;
        }
        let mu: Vec<f64> = (0..n).map(|i| mue[i] + mup[i] - mun[i]).collect();
        // the composition for the neutrino leakage (crate::hydro::neutrinos): μ_e, μ_p, μ_n and the free nucleons' mass
        // fractions
        let (xn, xp) = (sized("Xn", n)?, sized("Xp", n)?);
        let mut comp = Vec::with_capacity(NC * n);
        for i in 0..n {
            comp.extend_from_slice(&[mue[i], mup[i], mun[i], xn[i], xp[i]]);
        }
        let mut t = Self::assemble(xs, ys, ye, q, mu, Some(comp), shift_cgs / c2, t_cold, &src)?;
        // the entropy (k_B/baryon) is optional: only isentropic stars need it
        if f.dataset("entropy").is_ok() {
            t.entropy = sized("entropy", n)?;
        }
        t.plausible(&src)?;
        Ok(t)
    }

    /// An error when the speed of sound is imaginary or above that of light at more than half of the nodes: then the derivatives of the pressure do not
    /// belong to the table or have other units. Published tables have single regions of such nodes (LS220 4.2 %, SFHo 1.0 %), which the fluid tolerates.
    fn plausible(&self, src: &str) -> Result<(), String> {
        let (mut wrong, n) = (0, self.nr * self.nt * self.ny);
        for k in 0..self.ny {
            for j in 0..self.nt {
                for i in 0..self.nr {
                    let (rho, p) = (self.axis(0, i).exp(), self.node(Q_LNP, i, j, k).exp());
                    let h = 1.0 + self.node(Q_LNE, i, j, k).exp() - self.shift() + p / rho;
                    let cs2 = (self.node(Q_CHI, i, j, k) + p * self.node(Q_KAPPA, i, j, k) / (rho * rho)) / h;
                    wrong += usize::from(!(cs2 > 0.0 && cs2 <= 1.0));
                }
            }
        }
        if 2 * wrong > n {
            return Err(format!("{src}: the table is damaged: the speed of sound is imaginary or above that of light at {wrong} of its {n} points. Look at the sign and the units of dpdrhoe and dpderho (cgs), or download the table again"));
        }
        Ok(())
    }

    /// The table with the specific entropy s(ρ, T, Y_e) (k_B per baryon; ρ in code units, T in MeV) at its nodes,
    /// for tables built by [`Table::from_fn`].
    pub fn with_entropy(mut self, f: impl Fn(f64, f64, f64) -> f64) -> Self {
        let (nr, nt, ny) = (self.nr, self.nt, self.ny);
        let mut e = vec![0.0; nr * nt * ny];
        for k in 0..ny {
            for j in 0..nt {
                for i in 0..nr {
                    e[i + nr * (j + nt * k)] = f(self.axis(0, i).exp(), self.axis(1, j).exp(), self.axis(2, k));
                }
            }
        }
        self.entropy = e;
        self
    }

    /// Whether the table carries the specific entropy (stellarcollapse.org's tables do: the dataset `entropy`).
    pub fn has_entropy(&self) -> bool {
        !self.entropy.is_empty()
    }

    /// Write the table in the stellarcollapse.org layout (cgs, log₁₀; [`Table::read`] reads it back), with the energy
    /// shift `shift_cgs` (erg/g, at least the table's own) and μ_e, μ_p, μ_n chosen so that μ_e + μ_p − μ_n is the
    /// table's μ_ν (μ_p = μ_n = 0), or the composition block's μ_e, μ_p, μ_n and X_n, X_p where
    /// [`Table::set_composition`] set them. For tests and for passing synthetic tables to other programs.
    pub fn write_stellarcollapse(&self, path: &std::path::Path, shift_cgs: f64) -> Result<(), String> {
        use hdf5_pure::FileBuilder;
        let (nr, nt, ny) = (self.nr, self.nt, self.ny);
        let n = nr * nt * ny;
        let c2 = C_CGS * C_CGS;
        let mut b = FileBuilder::new();
        b.create_dataset("pointsrho").with_i32_data(&[nr as i32]);
        b.create_dataset("pointstemp").with_i32_data(&[nt as i32]);
        b.create_dataset("pointsye").with_i32_data(&[ny as i32]);
        let lr: Vec<f64> = (0..nr).map(|i| (self.axis(0, i).exp() * DENSITY_UNIT_CGS).log10()).collect();
        let lt: Vec<f64> = (0..nt).map(|i| self.axis(1, i).exp().log10()).collect();
        let ye: Vec<f64> = (0..ny).map(|i| self.axis(2, i)).collect();
        b.create_dataset("logrho").with_f64_data(&lr);
        b.create_dataset("logtemp").with_f64_data(&lt);
        b.create_dataset("ye").with_f64_data(&ye);
        b.create_dataset("energy_shift").with_f64_data(&[shift_cgs]);
        let mut cols: Vec<Vec<f64>> = (0..9).map(|_| Vec::with_capacity(n)).collect();
        for k in 0..ny {
            for j in 0..nt {
                for i in 0..nr {
                    let p = self.node(Q_LNP, i, j, k).exp() * DENSITY_UNIT_CGS * c2;
                    let eps = (self.node(Q_LNE, i, j, k).exp() - self.shift()) * c2;
                    cols[0].push(p.log10());
                    cols[1].push((eps + shift_cgs).log10());
                    cols[2].push(self.node(Q_CHI, i, j, k) * c2);
                    cols[3].push(self.node(Q_KAPPA, i, j, k) * DENSITY_UNIT_CGS);
                    let c = self.comp_node(i, j, k);
                    cols[4].push(c[C_MU_E]);
                    cols[5].push(c[C_MU_P]);
                    cols[6].push(c[C_MU_N]);
                    cols[7].push(c[C_XN]);
                    cols[8].push(c[C_XP]);
                }
            }
        }
        for (name, c) in ["logpress", "logenergy", "dpdrhoe", "dpderho", "mu_e", "mu_p", "mu_n", "Xn", "Xp"].iter().zip(&cols) {
            b.create_dataset(name).with_f64_data(c).with_shape(&[ny as u64, nt as u64, nr as u64]);
        }
        if self.has_entropy() {
            b.create_dataset("entropy").with_f64_data(&self.entropy).with_shape(&[ny as u64, nt as u64, nr as u64]);
        }
        let bytes = b.finish().map_err(|e| format!("HDF5: {e}"))?;
        std::fs::write(path, bytes).map_err(|e| format!("{}: {e}", path.display()))
    }

    #[inline]
    fn node(&self, q: usize, i: usize, j: usize, k: usize) -> f64 {
        self.data[HEADER + self.nr + self.nt + self.ny + NQ * (i + self.nr * (j + self.nt * k)) + q]
    }

    #[inline]
    fn axis(&self, a: usize, i: usize) -> f64 {
        let off = match a {
            0 => 0,
            1 => self.nr,
            _ => self.nr + self.nt,
        };
        self.data[HEADER + off + i]
    }

    /// The composition block's values at node (i, j, k).
    fn comp_node(&self, i: usize, j: usize, k: usize) -> [f64; NC] {
        let o = self.data[H_COMP] as usize + NC * (i + self.nr * (j + self.nt * k));
        std::array::from_fn(|c| self.data[o + c])
    }

    /// Composition value c linear in (x, z) at the temperature node j (`eos_tb_cbxz`).
    #[inline]
    fn comp_bxz(&self, c: usize, i: usize, fx: f64, j: usize, k: usize, fz: f64) -> f64 {
        let o = self.data[H_COMP] as usize;
        let at = |i: usize, k: usize| self.data[o + NC * (i + self.nr * (j + self.nt * k)) + c];
        let a = lerp(at(i, k), at(i + 1, k), fx);
        let b = lerp(at(i, k + 1), at(i + 1, k + 1), fx);
        lerp(a, b, fz)
    }

    /// μ_e, μ_p, μ_n (MeV), X_n, X_p at (ρ, y = ln T, Y_e) (`eos_tb_comp`): trilinear in (ln ρ, ln T, Y_e), as the
    /// other quantities (GRHayL's `NRPyEOS_linterp_one` interpolates the chemical potentials and mass fractions
    /// linearly too).
    pub fn composition_at(&self, rho: f64, y: f64, ye: f64) -> [f64; NC] {
        let (i, fx) = self.locate(0, Self::ln_pos(rho));
        let (j, fy) = self.locate(1, y);
        let (k, fz) = self.locate(2, ye);
        std::array::from_fn(|c| lerp(self.comp_bxz(c, i, fx, j, k, fz), self.comp_bxz(c, i, fx, j + 1, k, fz), fy))
    }

    /// Replace the composition block by `f(ρ, T, Y_e)` = [μ_e, μ_p, μ_n, X_n, X_p] at every node (synthetic tables
    /// for the neutrino tests; ρ in code units, T in MeV).
    pub fn set_composition(&mut self, f: impl Fn(f64, f64, f64) -> [f64; NC]) {
        let o = self.data[H_COMP] as usize;
        for k in 0..self.ny {
            for j in 0..self.nt {
                for i in 0..self.nr {
                    let v = f(self.axis(0, i).exp(), self.axis(1, j).exp(), self.axis(2, k));
                    let n = o + NC * (i + self.nr * (j + self.nt * k));
                    self.data[n..n + NC].copy_from_slice(&v);
                }
            }
        }
    }

    fn cold_ye_node(&self, i: usize) -> f64 {
        self.data[HEADER + self.nr + self.nt + self.ny + NQ * self.nr * self.nt * self.ny + i]
    }

    /// The interval and fraction of `v` along axis `a` (0: x, 1: y, 2: z), clamped to the table (`eos_tb_locate`).
    #[inline]
    pub fn locate(&self, a: usize, v: f64) -> (usize, f64) {
        let h = [H_X0, H_Y0, H_Z0][a];
        let n = [self.nr, self.nt, self.ny][a];
        let (v0, dvi, vl) = (self.data[h], self.data[h + 1], self.data[h + 2]);
        let v = v.max(v0).min(vl);
        let mut i = ((v - v0) * dvi).floor() as i64;
        if i < 0 {
            i = 0;
        }
        if i > n as i64 - 2 {
            i = n as i64 - 2;
        }
        let i = i as usize;
        (i, (v - self.axis(a, i)) * dvi)
    }

    /// Quantity q linear in (x, z) at the temperature node j (`eos_tb_bxz`).
    #[inline]
    fn bxz(&self, q: usize, i: usize, fx: f64, j: usize, k: usize, fz: f64) -> f64 {
        let a = lerp(self.node(q, i, j, k), self.node(q, i + 1, j, k), fx);
        let b = lerp(self.node(q, i, j, k + 1), self.node(q, i + 1, j, k + 1), fx);
        lerp(a, b, fz)
    }

    /// Quantity q at (x, y, z) (trilinear).
    pub fn interp(&self, q: usize, x: f64, y: f64, z: f64) -> f64 {
        let (i, fx) = self.locate(0, x);
        let (j, fy) = self.locate(1, y);
        let (k, fz) = self.locate(2, z);
        lerp(self.bxz(q, i, fx, j, k, fz), self.bxz(q, i, fx, j + 1, k, fz), fy)
    }

    /// The y = ln T at which quantity q (at fixed x, z) equals `target` (`eos_tb_invert`): bisection over the
    /// temperature nodes, then the linear solve; clamped to the table's temperatures.
    pub fn invert(&self, q: usize, x: f64, z: f64, target: f64) -> f64 {
        let (i, fx) = self.locate(0, x);
        let (k, fz) = self.locate(2, z);
        self.invert_nodes(|j| self.bxz(q, i, fx, j, k, fz), target)
    }

    /// The y at which the piecewise-linear function of y with values `b(j)` at the temperature nodes equals
    /// `target` ([`Table::invert`]'s search; clamped to the table's temperatures).
    #[inline]
    fn invert_nodes(&self, b: impl Fn(usize) -> f64, target: f64) -> f64 {
        let nt = self.nt;
        let b0 = b(0);
        if !(target > b0) {
            return self.axis(1, 0);
        }
        let bl = b(nt - 1);
        if target >= bl {
            return self.axis(1, nt - 1);
        }
        let (mut lo, mut hi, mut blo, mut bhi) = (0usize, nt - 1, b0, bl);
        while hi - lo > 1 {
            let mid = (lo + hi) / 2;
            let bm = b(mid);
            if bm < target {
                lo = mid;
                blo = bm;
            } else {
                hi = mid;
                bhi = bm;
            }
        }
        let (ylo, yhi) = (self.axis(1, lo), self.axis(1, hi));
        ylo + (target - blo) / (bhi - blo) * (yhi - ylo)
    }

    /// The entropy linear in (x, z) at the temperature node j (as [`Table::bxz`]).
    fn entropy_bxz(&self, i: usize, fx: f64, j: usize, k: usize, fz: f64) -> f64 {
        let s = |i: usize, k: usize| self.entropy[i + self.nr * (j + self.nt * k)];
        lerp(lerp(s(i, k), s(i + 1, k), fx), lerp(s(i, k + 1), s(i + 1, k + 1), fx), fz)
    }

    /// The specific entropy (k_B per baryon) at (ρ, y = ln T, Y_e): trilinear in (ln ρ, ln T, Y_e), as the other
    /// quantities (s itself, not its logarithm: it is not positive everywhere in every table). The table must carry
    /// the entropy ([`Table::has_entropy`]).
    pub fn entropy_at(&self, rho: f64, y: f64, ye: f64) -> f64 {
        assert!(self.has_entropy(), "{}: the table has no entropy", self.source);
        let (i, fx) = self.locate(0, Self::ln_pos(rho));
        let (j, fy) = self.locate(1, y);
        let (k, fz) = self.locate(2, ye);
        lerp(self.entropy_bxz(i, fx, j, k, fz), self.entropy_bxz(i, fx, j + 1, k, fz), fy)
    }

    /// y = ln T at (ρ, s, Y_e): the exact inversion of the interpolant (piecewise linear in ln T, as for p and ε),
    /// clamped to the table's temperatures. The table must carry the entropy.
    pub fn y_of_entropy(&self, rho: f64, s: f64, ye: f64) -> f64 {
        assert!(self.has_entropy(), "{}: the table has no entropy", self.source);
        let (i, fx) = self.locate(0, Self::ln_pos(rho));
        let (k, fz) = self.locate(2, ye);
        self.invert_nodes(|j| self.entropy_bxz(i, fx, j, k, fz), s)
    }

    /// The energy shift (code units).
    pub fn shift(&self) -> f64 {
        self.data[H_SHIFT]
    }

    /// ln of a positive value; −10³⁰⁰ (below every table value) for anything not above 10⁻³⁰⁰ (`eos_tb_lnpos`).
    #[inline]
    pub fn ln_pos(v: f64) -> f64 {
        if v > 1e-300 { ln(v) } else { -1e300 }
    }

    /// p at (ρ, y = ln T, Y_e).
    pub fn pressure_at(&self, rho: f64, y: f64, ye: f64) -> f64 {
        exp(self.interp(Q_LNP, Self::ln_pos(rho), y, ye))
    }

    /// ε at (ρ, y = ln T, Y_e).
    pub fn eps_at(&self, rho: f64, y: f64, ye: f64) -> f64 {
        exp(self.interp(Q_LNE, Self::ln_pos(rho), y, ye)) - self.shift()
    }

    /// y = ln T at (ρ, p, Y_e).
    pub fn y_of_p(&self, rho: f64, p: f64, ye: f64) -> f64 {
        self.invert(Q_LNP, Self::ln_pos(rho), ye, Self::ln_pos(p))
    }

    /// y = ln T at (ρ, ε, Y_e).
    pub fn y_of_eps(&self, rho: f64, eps: f64, ye: f64) -> f64 {
        self.invert(Q_LNE, Self::ln_pos(rho), ye, Self::ln_pos(eps + self.shift()))
    }

    /// ε, χ and κ at (ρ, p, Y_e) (`eos_tb_state`): T from p, then the three at (ρ, T, Y_e).
    pub fn state(&self, rho: f64, p: f64, ye: f64) -> (f64, f64, f64) {
        let x = Self::ln_pos(rho);
        let y = self.invert(Q_LNP, x, ye, Self::ln_pos(p));
        let (i, fx) = self.locate(0, x);
        let (j, fy) = self.locate(1, y);
        let (k, fz) = self.locate(2, ye);
        let at = |q: usize| lerp(self.bxz(q, i, fx, j, k, fz), self.bxz(q, i, fx, j + 1, k, fz), fy);
        (exp(at(Q_LNE)) - self.shift(), at(Q_CHI), at(Q_KAPPA))
    }

    /// ε, χ and κ at (ρ, y = ln T, Y_e) (`eos_tb_state_t`): no inversion; the fluid's states carry their T.
    pub fn state_t(&self, rho: f64, y: f64, ye: f64) -> (f64, f64, f64) {
        let x = Self::ln_pos(rho);
        let (i, fx) = self.locate(0, x);
        let (j, fy) = self.locate(1, y);
        let (k, fz) = self.locate(2, ye);
        let at = |q: usize| lerp(self.bxz(q, i, fx, j, k, fz), self.bxz(q, i, fx, j + 1, k, fz), fy);
        (exp(at(Q_LNE)) - self.shift(), at(Q_CHI), at(Q_KAPPA))
    }

    /// y = ln T of a recovered cell (`eos_tb_lt_recovered`): ε from the undensitized D, τ and the recovered ρ, p
    /// (τ + D + p = ρhW², W = D/ρ, so h = (τ + D + p) ρ/D² and ε = h − 1 − p/ρ), then T(ρ, ε, Y_e). From ε, not
    /// from p: p need not increase with T (in parts of the LS220 table it falls), ε does (c_v > 0).
    pub fn lt_recovered(&self, d: f64, tau: f64, rho: f64, p: f64, ye: f64) -> f64 {
        let eps = (tau + d + p) * rho / (d * d) - 1.0 - p / rho;
        self.y_of_eps(rho, eps, ye)
    }

    /// p at (ρ, ε, Y_e) (`eos_tb_p_of_eps`).
    pub fn pressure_of_eps(&self, rho: f64, eps: f64, ye: f64) -> f64 {
        let x = Self::ln_pos(rho);
        let y = self.invert(Q_LNE, x, ye, Self::ln_pos(eps + self.shift()));
        exp(self.interp(Q_LNP, x, y, ye))
    }

    /// Y_e^β at ln ρ = x (`eos_tb_cold_ye`).
    pub fn cold_ye_x(&self, x: f64) -> f64 {
        let (i, fx) = self.locate(0, x);
        lerp(self.cold_ye_node(i), self.cold_ye_node(i + 1), fx)
    }

    /// Y_e of the β-equilibrated cold slice at density ρ.
    pub fn cold_ye(&self, rho: f64) -> f64 {
        self.cold_ye_x(Self::ln_pos(rho))
    }

    /// The cold slice's pressure p(ρ, T_cold, Y_e^β(ρ)).
    pub fn cold_pressure(&self, rho: f64) -> f64 {
        let x = Self::ln_pos(rho);
        exp(self.interp(Q_LNP, x, self.data[H_YCOLD], self.cold_ye_x(x)))
    }

    /// The cold slice at the density node i: ln p, ln(ε + shift) and Y_e^β.
    fn cold_node(&self, i: usize) -> (f64, f64, f64) {
        let (x, y, ye) = (self.axis(0, i), self.data[H_YCOLD], self.cold_ye_node(i));
        (self.interp(Q_LNP, x, y, ye), self.interp(Q_LNE, x, y, ye), ye)
    }

    /// The cold slice as FUKA 3.0's `grhayl_eos_tabulated` evaluates it: (p, ε, Y_e) at ρ from GRHayL's 1D lookup
    /// of the slice's values at the density nodes (`NRPyEOS_tabulated_compute_{P,Ye,eps}_from_rho`, GRHayL's
    /// `additional_eos_tools` branch), here with this table's node values. For p and Y_e GRHayL locates the cell
    /// by `find_left_index_uniform_array`, which returns the NEAREST node ((x − x₀)/Δx + 0.5, truncated), not the
    /// left one, and then uses that node's right-hand cell: in the upper half of each cell the next cell's line is
    /// extrapolated backwards (a kink in the slice, the crust–core transition, gives several per cent in p). ε is
    /// located by bisection (the left node, as [`Table::locate`]). ρ is clamped to the table, the cell to the last
    /// one (GRHayL itself would read past the end of its arrays in the last half cell).
    pub fn cold_grhayl_lookup(&self, rho: f64) -> (f64, f64, f64) {
        let (x0, dvi, xl) = (self.data[H_X0], self.data[H_DXI], self.data[H_XL]);
        let x = Self::ln_pos(rho).max(x0).min(xl);
        let near = (((x - x0) * dvi + 0.5) as i64).clamp(0, self.nr as i64 - 2) as usize;
        self.cold_grhayl_from(x, near)
    }

    /// [`Table::cold_grhayl_lookup`] with the other of the two nodes that are equally near, where ρ lies within `tol`
    /// cells of a density cell's middle (None elsewhere): there round-off in ρ decides which node GRHayL takes, and
    /// the two lines differ at a kink of the slice.
    pub fn cold_grhayl_other_node(&self, rho: f64, tol: f64) -> Option<(f64, f64, f64)> {
        let (x0, dvi, xl) = (self.data[H_X0], self.data[H_DXI], self.data[H_XL]);
        let x = Self::ln_pos(rho).max(x0).min(xl);
        let s = (x - x0) * dvi + 0.5;
        let upper = s.round();
        if (s - upper).abs() > tol || upper < 1.0 || upper as usize > self.nr - 2 {
            return None;
        }
        let upper = upper as usize;
        Some(self.cold_grhayl_from(x, if s as usize == upper { upper - 1 } else { upper }))
    }

    /// The lookup of [`Table::cold_grhayl_lookup`] at x = ln ρ with the node `near` for p and Y_e.
    fn cold_grhayl_from(&self, x: f64, near: usize) -> (f64, f64, f64) {
        let dvi = self.data[H_DXI];
        let (a, b) = (self.cold_node(near), self.cold_node(near + 1));
        let f = (x - self.axis(0, near)) * dvi;
        let (left, fl) = self.locate(0, x);
        let (el, er) = if left == near { (a.1, b.1) } else { (self.cold_node(left).1, self.cold_node(left + 1).1) };
        (exp(lerp(a.0, b.0, f)), exp(lerp(el, er, fl)) - self.shift(), lerp(a.2, b.2, f))
    }

    /// The cold slice's ε.
    pub fn cold_eps(&self, rho: f64) -> f64 {
        let x = Self::ln_pos(rho);
        exp(self.interp(Q_LNE, x, self.data[H_YCOLD], self.cold_ye_x(x))) - self.shift()
    }

    /// The density of the cold pressure p (bisection in ln ρ over the table; clamped to it).
    pub fn cold_rho_of_p(&self, p: f64) -> f64 {
        let (mut lo, mut hi) = (self.data[H_X0], self.data[H_XL]);
        if p <= self.cold_pressure(lo.exp()) {
            return lo.exp();
        }
        if p >= self.cold_pressure(hi.exp()) {
            return hi.exp();
        }
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if self.cold_pressure(mid.exp()) < p {
                lo = mid;
            } else {
                hi = mid;
            }
            if hi - lo < 1e-15 * (1.0 + mid.abs()) {
                break;
            }
        }
        (0.5 * (lo + hi)).exp()
    }

    /// The lowest and highest density, temperature (MeV) and Y_e of the table.
    pub fn ranges(&self) -> [(f64, f64); 3] {
        [(self.data[H_X0].exp(), self.data[H_XL].exp()), (self.data[H_Y0].exp(), self.data[H_YL].exp()), (self.data[H_Z0], self.data[H_ZL])]
    }

    /// Whether the cold slice has densities at which the table holds no Y_e in β-equilibrium, in words: the slice (and
    /// so a star's Y_e there) takes the nearest Y_e of the table.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn without_equilibrium(&self) -> Option<String> {
        self.no_root.map(|(n, lo, hi)| {
            let cgs = |i: usize| self.axis(0, i).exp() * DENSITY_UNIT_CGS;
            format!("{}: no Y_e of the table is in beta-equilibrium at T = {} MeV for {n} of its {} densities, between {:.3e} and {:.3e} g/cm^3: the cold slice takes the Y_e nearest to it there", self.source, self.t_cold, self.nr, cgs(lo), cgs(hi))
        })
    }

    /// Y_e^β at every density node at T_cold (module notes).
    fn beta_equilibrium(&mut self) {
        let (nr, nt, ny) = (self.nr, self.nt, self.ny);
        let (j, fy) = self.locate(1, self.data[H_YCOLD]);
        let base = HEADER + nr + nt + ny + NQ * nr * nt * ny;
        for i in 0..nr {
            let m: Vec<f64> = (0..ny).map(|k| lerp(self.mu[i + nr * (j + nt * k)], self.mu[i + nr * (j + 1 + nt * k)], fy)).collect();
            let zs: Vec<f64> = (0..ny).map(|k| self.axis(2, k)).collect();
            let ye = match (0..ny - 1).find(|&k| m[k] == 0.0 || (m[k] < 0.0) != (m[k + 1] < 0.0)) {
                Some(k) if m[k] == 0.0 => zs[k],
                Some(k) => zs[k] + m[k] / (m[k] - m[k + 1]) * (zs[k + 1] - zs[k]),
                None => {
                    self.no_root = Some(self.no_root.map_or((1, i, i), |(n, lo, _)| (n + 1, lo, i)));
                    let k = (0..ny).min_by(|&a, &b| m[a].abs().total_cmp(&m[b].abs())).unwrap();
                    zs[k]
                }
            };
            self.data[base + i] = ye;
        }
    }

    /// The Palenzuela et al. (2015) primitive recovery for this table (`eos_tb_to_prim`), see
    /// [`super::Tabulated::to_prim`].
    pub fn recover(&self, d: f64, s: f64, tau: f64, ye: f64) -> Result<(f64, f64, f64), String> {
        let q = tau / d;
        let r = s / d;
        let lo = 1.0 + q;
        let f = |x: f64| -> f64 {
            let rx = r / x;
            let w = 1.0 / (1.0 - rx * rx).sqrt();
            let rho = d / w;
            let eps = -1.0 + x * (1.0 - w * w) / w + w * (1.0 + q);
            let p = self.pressure_of_eps(rho, eps, ye);
            x - (1.0 + eps + p / rho) * w
        };
        let flo = f(lo);
        let mut hi = 2.0 * lo;
        let mut fhi = f(hi);
        let mut n = 0;
        while !(flo * fhi < 0.0) {
            n += 1;
            if n > 30 || !fhi.is_finite() || !flo.is_finite() {
                return Err(format!("tabulated con2prim: no bracket (D = {d:e}, |S| = {s:e}, tau = {tau:e}, Ye = {ye})"));
            }
            hi *= 2.0;
            fhi = f(hi);
        }
        let x = brent(&f, lo, hi, flo, fhi, 1e-14 * lo);
        let rx = r / x;
        let w = 1.0 / (1.0 - rx * rx).sqrt();
        let rho = d / w;
        let eps = -1.0 + x * (1.0 - w * w) / w + w * (1.0 + q);
        let p = self.pressure_of_eps(rho, eps, ye);
        Ok((rho, rx, p))
    }
}

/// Brent–Dekker root of `f` in [a, b] with f(a) fa and f(b) fb of opposite signs, to the absolute tolerance `tol`
/// (at most 100 evaluations): the form of Numerical Recipes (Press et al. 2007, sec. 9.3, `zbrent`). The GPU's
/// `eos_tb_brent` runs the same operations.
pub fn brent(f: &dyn Fn(f64) -> f64, a: f64, b: f64, fa: f64, fb: f64, tol: f64) -> f64 {
    const EPS: f64 = 2.220446049250313e-16;
    let (mut a, mut b, mut fa, mut fb) = (a, b, fa, fb);
    let (mut c, mut fc) = (b, fb);
    let (mut d, mut e) = (b - a, b - a);
    for _ in 0..100 {
        if (fb > 0.0 && fc > 0.0) || (fb < 0.0 && fc < 0.0) {
            c = a;
            fc = fa;
            d = b - a;
            e = d;
        }
        if fc.abs() < fb.abs() {
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }
        let tol1 = 2.0 * EPS * b.abs() + 0.5 * tol;
        let xm = 0.5 * (c - b);
        if xm.abs() <= tol1 || fb == 0.0 {
            return b;
        }
        if e.abs() >= tol1 && fa.abs() > fb.abs() {
            let s = fb / fa;
            let (mut p, mut q);
            if a == c {
                p = 2.0 * xm * s;
                q = 1.0 - s;
            } else {
                let qq = fa / fc;
                let r = fb / fc;
                p = s * (2.0 * xm * qq * (qq - r) - (b - a) * (r - 1.0));
                q = (qq - 1.0) * (r - 1.0) * (s - 1.0);
            }
            if p > 0.0 {
                q = -q;
            }
            p = p.abs();
            let min1 = 3.0 * xm * q - (tol1 * q).abs();
            let min2 = (e * q).abs();
            if 2.0 * p < min1.min(min2) {
                e = d;
                d = p / q;
            } else {
                d = xm;
                e = d;
            }
        } else {
            d = xm;
            e = d;
        }
        a = b;
        fa = fb;
        if d.abs() > tol1 {
            b += d;
        } else {
            b += if xm >= 0.0 { tol1.abs() } else { -tol1.abs() };
        }
        fb = f(b);
    }
    b
}

/// Tables read once per (path, T_cold) and kept for the life of the program (the fluids hold a `&'static`).
/// An error is a [`crate::Error::Eos`].
pub fn load(path: &std::path::Path, t_cold: f64) -> crate::Result<&'static Table> {
    load_s(path, t_cold).map_err(crate::Error::eos)
}

fn load_s(path: &std::path::Path, t_cold: f64) -> Result<&'static Table, String> {
    use std::collections::HashMap;
    use std::sync::{Mutex, OnceLock};
    static CACHE: OnceLock<Mutex<HashMap<(std::path::PathBuf, u64), &'static Table>>> = OnceLock::new();
    let key = (path.to_path_buf(), t_cold.to_bits());
    let mut m = CACHE.get_or_init(|| Mutex::new(HashMap::new())).lock().map_err(|_| "table cache poisoned".to_string())?;
    if let Some(t) = m.get(&key) {
        return Ok(t);
    }
    let t: &'static Table = Box::leak(Box::new(Table::read(path, t_cold)?));
    m.insert(key, t);
    Ok(t)
}

/// The closed-form model of the synthetic tables ([`synthetic`]): a cold polytrope p_c = K ρ^Γ_c with an ideal-gas
/// thermal part p_th = (Γ_th − 1) ρ ε_th, ε_th = a T (1 + Y_e) (T in MeV), and μ_ν linear in Y_e with a known
/// β-equilibrium.
pub mod model {
    /// The model's parameters.
    #[derive(Clone, Copy, Debug)]
    pub struct IdealModel {
        /// Cold polytrope p_c = K ρ^Γ_c.
        pub k: f64,
        pub gamma_c: f64,
        /// Thermal index.
        pub gamma_th: f64,
        /// ε_th = a T (1 + Y_e), T in MeV.
        pub a: f64,
    }

    impl IdealModel {
        /// p, ε at (ρ, T, Y_e).
        pub fn p_eps(&self, rho: f64, t: f64, ye: f64) -> (f64, f64) {
            let pc = self.k * rho.powf(self.gamma_c);
            let ec = pc / ((self.gamma_c - 1.0) * rho);
            let eth = self.a * t * (1.0 + ye);
            (pc + (self.gamma_th - 1.0) * rho * eth, ec + eth)
        }

        /// χ = ∂p/∂ρ|_ε, κ = ∂p/∂ε|_ρ at (ρ, T, Y_e).
        pub fn chi_kappa(&self, rho: f64, t: f64, ye: f64) -> (f64, f64) {
            let pc = self.k * rho.powf(self.gamma_c);
            let ec = pc / ((self.gamma_c - 1.0) * rho);
            let (_, eps) = self.p_eps(rho, t, ye);
            // p = p_c(ρ) + (Γ_th − 1) ρ (ε − ε_c(ρ)), dε_c/dρ = p_c/ρ²
            let gt = self.gamma_th - 1.0;
            (self.gamma_c * pc / rho + gt * (eps - ec) - gt * pc / rho, gt * rho)
        }

        /// β-equilibrium of the model: μ_ν = 0 at Y_e = 0.05 + 0.2 ρ/(ρ + 10⁻³) (any smooth function would do).
        pub fn mu_nu(&self, rho: f64, ye: f64) -> f64 {
            ye - (0.05 + 0.2 * rho / (rho + 1e-3))
        }
    }
}

/// A synthetic table of [`model::IdealModel`]: ρ from 10⁻¹⁴ to 10⁻² (code units), T from 10⁻³ to 100 MeV, Y_e
/// from 0.01 to 0.6, with `n` = (n_ρ, n_T, n_Ye) nodes.
pub fn synthetic(m: model::IdealModel, n: [usize; 3], t_cold: f64) -> Table {
    let axes = [((1e-14f64).ln(), (1e-2f64).ln(), n[0]), ((1e-3f64).ln(), (100f64).ln(), n[1]), (0.01, 0.6, n[2])];
    Table::from_fn(axes, 0.0, t_cold, "synthetic ideal gas", |rho, t, ye| {
        let (p, eps) = m.p_eps(rho, t, ye);
        let (chi, kappa) = m.chi_kappa(rho, t, ye);
        NodeValues { p, eps, chi, kappa, mu_nu: m.mu_nu(rho, ye) }
    })
    .expect("a valid synthetic table")
}

/// [`synthetic`] with bound matter, as in a nuclear table: ε lowered by the constant `bind`, the energy shift just above it. A constant in ε
/// changes neither the pressure nor the first law, so the matter is the same and only the zero of its energy differs.
#[cfg(test)]
pub fn bound(m: model::IdealModel, n: [usize; 3], t_cold: f64, bind: f64) -> Table {
    let axes = [((1e-14f64).ln(), (1e-2f64).ln(), n[0]), ((1e-3f64).ln(), (100f64).ln(), n[1]), (0.01, 0.6, n[2])];
    Table::from_fn(axes, bind + 1e-6, t_cold, "synthetic, bound", |rho, t, ye| {
        let ((p, eps), (chi, kappa)) = (m.p_eps(rho, t, ye), m.chi_kappa(rho, t, ye));
        NodeValues { p, eps: eps - bind, chi, kappa, mu_nu: m.mu_nu(rho, ye) }
    })
    .expect("a valid synthetic table")
}

/// A synthetic table of the ideal gas p = (Γ − 1) ρ ε with ε = a T e^{Y_e} (T in MeV): ln p and ln ε are linear in
/// (ln ρ, ln T, Y_e), so the trilinear interpolation of both is exact (to round-off) and the table must reproduce
/// the Γ-law EOS of [`crate::hydro::eos::GammaLaw`]. ρ from 10⁻¹⁴ to 10⁻², T from 10⁻³ to 100 MeV, Y_e from 0.01 to 0.6.
pub fn ideal_gas(gamma: f64, a: f64, n: [usize; 3]) -> Table {
    let axes = [((1e-14f64).ln(), (1e-2f64).ln(), n[0]), ((1e-3f64).ln(), (100f64).ln(), n[1]), (0.01, 0.6, n[2])];
    Table::from_fn(axes, 0.0, 1e-3, "synthetic ideal gas (Gamma-law)", |rho, t, ye| {
        let eps = a * t * ye.exp();
        let p = (gamma - 1.0) * rho * eps;
        NodeValues { p, eps, chi: (gamma - 1.0) * eps, kappa: (gamma - 1.0) * rho, mu_nu: ye - 0.1 }
    })
    .expect("a valid synthetic table")
}

/// A synthetic table whose cold slice has a kink at a density node, as the crust–core transition of a nuclear
/// table (tests of FUKA's lookup, [`Table::cold_grhayl_lookup`]): the cold pressure K ρ² (K = 100) above the node
/// nearest ρ = 10⁻⁴ and continuous with Γ = 1.4 below it, the thermal part of [`model::IdealModel`] (Γ_th = 1.75,
/// a = 10⁻³), and Y_e^β linear in ln ρ with slopes 0.003 below and 0.02 above the kink (0.1 at it). Axes as
/// [`synthetic`]'s; the cold slice at `t_cold` MeV.
#[cfg(test)]
pub fn kinked(n: [usize; 3], t_cold: f64) -> Table {
    let axes = [((1e-14f64).ln(), (1e-2f64).ln(), n[0]), ((1e-3f64).ln(), (100f64).ln(), n[1]), (0.01, 0.6, n[2])];
    let dx = (axes[0].1 - axes[0].0) / (n[0] - 1) as f64;
    let xk = axes[0].0 + (((1e-4f64).ln() - axes[0].0) / dx).round() * dx;
    let (k, rk) = (100.0, xk.exp());
    let (g1, pk) = (1.4, k * rk * rk);
    Table::from_fn(axes, 0.0, t_cold, "synthetic kinked slice", move |rho, t, ye| {
        let (pc, ec) = if rho <= rk { (pk * (rho / rk).powf(g1), pk * (rho / rk).powf(g1) / ((g1 - 1.0) * rho)) } else { (k * rho * rho, k * rho + pk / ((g1 - 1.0) * rk) - k * rk) };
        let eth = 1e-3 * t * (1.0 + ye);
        let l = (rho / rk).ln();
        let ye_beta = 0.1 + if l <= 0.0 { 0.003 } else { 0.02 } * l;
        NodeValues { p: pc + 0.75 * rho * eth, eps: ec + eth, chi: 0.0, kappa: 0.75 * rho, mu_nu: ye - ye_beta }
    })
    .expect("a valid synthetic table")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hydro::eos::{Eos, Tabulated};
    use crate::hydro::eos::GammaLaw;
    use crate::hydro::fluid::Prim;

    fn leak(t: Table) -> &'static Table {
        Box::leak(Box::new(t))
    }

    /// The interpolation of the ideal-gas table is exact to round-off between the nodes (ln p, ln ε linear), and the
    /// inversions T(ρ, p, Y_e), T(ρ, ε, Y_e) return the temperature of the closed form.
    #[test]
    fn ideal_gas_interpolation_and_inversion_to_round_off() {
        let (g, a) = (5.0 / 3.0, 1e-2);
        let t = ideal_gas(g, a, [57, 41, 13]);
        let mut worst = [0.0f64; 4];
        let mut n = 0;
        for &rho in &[3.3e-14, 1e-11, 7.7e-9, 1.234e-5, 4e-4, 9.1e-3] {
            for &temp in &[1.3e-3, 0.0137, 0.5, 7.0, 91.0] {
                for &ye in &[0.013, 0.1, 0.27, 0.5, 0.59] {
                    let eps = a * temp * f64::exp(ye);
                    let p = (g - 1.0) * rho * eps;
                    let y = temp.ln();
                    let e1 = (t.pressure_at(rho, y, ye) / p - 1.0).abs();
                    let e2 = (t.eps_at(rho, y, ye) / eps - 1.0).abs();
                    let e3 = (t.y_of_p(rho, p, ye).exp() / temp - 1.0).abs();
                    let e4 = (t.y_of_eps(rho, eps, ye).exp() / temp - 1.0).abs();
                    for (w, e) in worst.iter_mut().zip([e1, e2, e3, e4]) {
                        *w = w.max(e);
                    }
                    n += 1;
                }
            }
        }
        println!("ideal-gas table, {n} states: largest relative error p {:.1e}, eps {:.1e}, T(p) {:.1e}, T(eps) {:.1e}", worst[0], worst[1], worst[2], worst[3]);
        assert!(worst.iter().all(|w| *w < 1e-11), "{worst:?}");
        // outside the table: clamped to its edges
        let edge = t.pressure_at(1e-20, (1e-3f64).ln(), 0.01);
        assert!((edge / ((g - 1.0) * 1e-14 * a * 1e-3 * f64::exp(0.01)) - 1.0).abs() < 1e-11);
        assert_eq!(t.y_of_p(1e-5, 1e-40, 0.3), (1e-3f64).ln());
        assert_eq!(t.y_of_p(1e-5, 1.0, 0.3), (100f64).ln());
    }

    /// The table's EOS functions equal the Γ-law's (h, c_s²) to round-off, and its primitive recovery (Palenzuela et
    /// al.'s, bracketed) inverts prim → cons like the Γ-law's Newton iteration, at rest and up to W = 7.
    #[test]
    fn ideal_gas_table_recovers_like_the_gamma_law() {
        let (g, a) = (2.0, 1e-2);
        let tab = Eos::Tabulated(Tabulated::new(leak(ideal_gas(g, a, [49, 33, 9])), 1e-3, -1.0));
        let gl = Eos::GammaLaw(GammaLaw { gamma: g });
        let mut worst = [0.0f64; 3];
        let mut n = 0;
        for &rho in &[1e-10, 3e-7, 1e-4, 2e-3] {
            for &temp in &[2e-3, 0.3, 10.0, 80.0] {
                for &ye in &[0.05, 0.3, 0.55] {
                    let p = (g - 1.0) * rho * a * temp * f64::exp(ye);
                    let (h_t, c_t) = tab.enthalpy_cs2_y(rho, p, ye);
                    let h_g = gl.enthalpy(rho, p);
                    let c_g = gl.cs2(rho, p, h_g);
                    worst[0] = worst[0].max((h_t / h_g - 1.0).abs());
                    worst[1] = worst[1].max((c_t / c_g - 1.0).abs());
                    for v in [0.0, 0.5, -0.9, 0.99] {
                        let q = Prim { rho, v, p };
                        let u = gl.to_cons(&q);
                        let r = tab.to_prim_with_floor_y(&u, 0.0, 0.0, ye).unwrap();
                        let e = (r.rho / rho - 1.0).abs().max((r.p / p - 1.0).abs()).max((r.v - v).abs());
                        worst[2] = worst[2].max(e);
                        n += 1;
                    }
                }
            }
        }
        println!("ideal-gas table against the Gamma-law, {n} recoveries: largest relative error h {:.1e}, c_s^2 {:.1e}, recovered (rho, v, p) {:.1e}", worst[0], worst[1], worst[2]);
        assert!(worst[0] < 1e-12, "{worst:?}");
        // χ = (Γ − 1)ε is exponential in ln T and Y_e: its trilinear interpolation errs by about (Δ ln T)²/8
        // (Δ ln T = 0.36 here)
        assert!(worst[1] < 3e-2, "{worst:?}");
        assert!(worst[2] < 1e-9, "{worst:?}");
    }

    /// GRHayL's `find_left_index_uniform_array` (`NRPyEOS_tabulated_compute_Ye_of_rho_beq_constant_T.c`,
    /// branch `additional_eos_tools` at 3ffdd51), ported as it is: C's conversion of the double to int truncates.
    fn ghl_find_left_index_uniform_array(_nx: usize, x_arr: &[f64], x: f64) -> usize {
        ((x - x_arr[0]) / (x_arr[1] - x_arr[0]) + 0.5) as i32 as usize
    }

    /// GRHayL's `find_left_index_bisection` (same file), ported as it is (inside the array: no error branches).
    fn ghl_find_left_index_bisection(nx: usize, x_arr: &[f64], x: f64) -> usize {
        let (mut ia, mut ib) = (0usize, nx - 1);
        let (a, mut b) = (x_arr[ia] - x, x_arr[ib] - x);
        if a == 0.0 {
            return ia;
        }
        if b == 0.0 {
            return ib;
        }
        loop {
            let ic = (ia + ib) / 2;
            let c = x_arr[ic] - x;
            if c == 0.0 {
                return ic;
            } else if b * c < 0.0 {
                ia = ic;
            } else {
                ib = ic;
                b = c;
            }
            if ib - ia <= 1 {
                break;
            }
        }
        ia
    }

    /// GRHayL's `linterp` (same file).
    fn ghl_linterp(x_arr: &[f64], y_arr: &[f64], x: f64, find: fn(usize, &[f64], f64) -> usize) -> f64 {
        let i0 = find(x_arr.len(), x_arr, x);
        let (x0, x1, y0, y1) = (x_arr[i0], x_arr[i0 + 1], y_arr[i0], y_arr[i0 + 1]);
        (y0 * (x1 - x) + y1 * (x - x0)) / (x1 - x0)
    }

    /// FUKA's evaluation of the cold slice ([`Table::cold_grhayl_lookup`]) equals GRHayL's C functions (ported
    /// above as the oracle) applied to the slice's values at the density nodes, in both halves of every cell
    /// below the last; at the kink it departs from the slice by several per cent in p (the effect seen with
    /// FUKA 3.0 and the APR table), and at the nodes it is the slice.
    #[test]
    fn grhayl_lookup_of_the_cold_slice() {
        let t = kinked([121, 21, 31], 1e-3);
        let xs: Vec<f64> = (0..t.nr).map(|i| t.axis(0, i)).collect();
        let yc = t.data[H_YCOLD];
        let ye: Vec<f64> = (0..t.nr).map(|i| t.cold_ye_node(i)).collect();
        let lp: Vec<f64> = (0..t.nr).map(|i| t.interp(Q_LNP, xs[i], yc, ye[i])).collect();
        let le: Vec<f64> = (0..t.nr).map(|i| t.interp(Q_LNE, xs[i], yc, ye[i])).collect();
        let (mut worst, mut kink) = (0.0f64, 0.0f64);
        for i in 0..t.nr - 2 {
            for f in [0.0, 0.1, 0.3, 0.49, 0.51, 0.7, 0.95] {
                let x = xs[i] + f * (xs[i + 1] - xs[i]);
                let rho = x.exp();
                let (p, e, y) = t.cold_grhayl_lookup(rho);
                let x = rho.ln();
                let pg = ghl_linterp(&xs, &lp, x, ghl_find_left_index_uniform_array).exp();
                let eg = ghl_linterp(&xs, &le, x, ghl_find_left_index_bisection).exp() - t.shift();
                let yg = ghl_linterp(&xs, &ye, x, ghl_find_left_index_uniform_array);
                worst = worst.max((p / pg - 1.0).abs()).max((e / eg - 1.0).abs()).max((y - yg).abs());
                kink = kink.max((p / t.cold_pressure(rho) - 1.0).abs());
            }
        }
        println!("GRHayL's lookup: largest difference from the ported C {worst:.1e}; from the slice itself |dp/p| {kink:.3}");
        assert!(worst < 1e-13, "{worst:e}");
        assert!(kink > 0.05, "{kink}");
        for i in [3, 60, 100] {
            let rho = xs[i].exp();
            let (p, e, y) = t.cold_grhayl_lookup(rho);
            assert!((p / t.cold_pressure(rho) - 1.0).abs() < 1e-12 && (e / t.cold_eps(rho) - 1.0).abs() < 1e-12 && (y - t.cold_ye(rho)).abs() < 1e-14);
        }
        // at a cell's middle: just below and just above it the lookup takes different nodes, and the other node's value
        // is that of the other side; away from the middle, and at the table's ends, there is no other node
        let mut jump = 0.0f64;
        for i in 0..t.nr - 2 {
            let at = |f: f64| (xs[i] + f * (xs[i + 1] - xs[i])).exp();
            let (below, above) = (at(0.5 - 1e-11), at(0.5 + 1e-11));
            let (pb, pa) = (t.cold_grhayl_lookup(below), t.cold_grhayl_lookup(above));
            let (ob, oa) = (t.cold_grhayl_other_node(below, 1e-9).unwrap(), t.cold_grhayl_other_node(above, 1e-9).unwrap());
            assert!((ob.0 / pa.0 - 1.0).abs() < 1e-9 && (oa.0 / pb.0 - 1.0).abs() < 1e-9 && (ob.2 - pa.2).abs() < 1e-9 && (oa.2 - pb.2).abs() < 1e-9, "cell {i}");
            jump = jump.max((pa.0 / pb.0 - 1.0).abs());
            assert!([0.0, 0.3, 0.5 - 1e-8, 0.5 + 1e-8, 0.9].iter().all(|&f| t.cold_grhayl_other_node(at(f), 1e-9).is_none()), "cell {i}");
        }
        assert!(jump > 0.01, "{jump}");
        // the ends: clamped to the table and to its last cell
        let (r0, r1) = t.ranges()[0];
        assert!(t.cold_grhayl_other_node(r0 * 0.5, 1e-9).is_none() && t.cold_grhayl_other_node(r1 * 2.0, 1e-9).is_none());
        assert_eq!(t.cold_grhayl_lookup(r0 * 0.5), t.cold_grhayl_lookup(r0));
        assert!((t.cold_grhayl_lookup(r1).0 / t.cold_pressure(r1) - 1.0).abs() < 1e-12);
    }

    /// β-equilibrium of the model (μ_ν linear in Y_e, zero at a known Y_e(ρ)) is found exactly at the density
    /// nodes, and the cold slice inverts p ↔ ρ.
    #[test]
    fn beta_equilibrium_and_cold_slice() {
        let m = model::IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 };
        let t = synthetic(m, [161, 21, 31], 1e-3);
        let mut worst = 0.0f64;
        for i in 0..t.nr {
            let rho = t.axis(0, i).exp();
            let want = 0.05 + 0.2 * rho / (rho + 1e-3);
            worst = worst.max((t.cold_ye(rho) - want).abs());
        }
        println!("beta-equilibrium Ye at the density nodes: largest error {worst:.1e}");
        assert!(worst < 1e-14);
        for rho in [1e-9, 3e-6, 1.28e-3] {
            let p = t.cold_pressure(rho);
            assert!((t.cold_rho_of_p(p) / rho - 1.0).abs() < 1e-12);
            let (pm, em) = m.p_eps(rho, 1e-3, t.cold_ye(rho));
            assert!((p / pm - 1.0).abs() < 1e-3 && (t.cold_eps(rho) / em - 1.0).abs() < 1e-3, "{p} {pm}");
        }
    }

    /// Densities at which no Y_e of the table is in β-equilibrium are counted and said; the slice takes the nearest Y_e.
    #[test]
    fn a_table_without_equilibrium_says_so() {
        let axes = [((1e-14f64).ln(), (1e-2f64).ln(), 13), ((1e-3f64).ln(), (100f64).ln(), 5), (0.01, 0.6, 7)];
        let m = model::IdealModel { k: 100.0, gamma_c: 2.0, gamma_th: 1.75, a: 1e-3 };
        let table = |low: f64| {
            Table::from_fn(axes, 0.0, 1e-3, "synthetic", |rho, t, ye| {
                let ((p, eps), (chi, kappa)) = (m.p_eps(rho, t, ye), m.chi_kappa(rho, t, ye));
                NodeValues { p, eps, chi, kappa, mu_nu: if rho < low { 0.7 - ye } else { m.mu_nu(rho, ye) } }
            })
            .unwrap()
        };
        assert_eq!(table(0.0).without_equilibrium(), None);
        let t = table(3e-12);
        let said = t.without_equilibrium().unwrap();
        println!("{said}");
        assert!(said.contains("for 3 of its 13 densities") && t.cold_ye(1e-13) == 0.6, "{said}");
    }

    /// Brent's method finds a root to the tolerance.
    #[test]
    fn brent_finds_roots() {
        let f = |x: f64| x * x * x - 2.0;
        let r = brent(&f, 0.0, 3.0, f(0.0), f(3.0), 1e-15);
        assert!((r - 2f64.cbrt()).abs() < 1e-14);
    }

    /// A table written in the stellarcollapse.org layout (cgs, log₁₀, HDF5) reads back as the table built in code
    /// units directly (to the round-off of the unit conversions).
    #[test]
    fn stellarcollapse_hdf5_layout_reads_back() {
        let (g, a) = (5.0 / 3.0, 1e-2);
        let t = ideal_gas(g, a, [9, 7, 5]);
        let (nr, nt, ny) = (t.nr, t.nt, t.ny);
        let c2 = C_CGS * C_CGS;
        let shift_cgs = 2.0e18;
        let dir = std::env::temp_dir().join(format!("nr_eos_table_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("ideal.h5");
        t.write_stellarcollapse(&path, shift_cgs).unwrap();
        let r = Table::read(&path, 1e-3).unwrap();
        assert_eq!((r.nr, r.nt, r.ny), (nr, nt, ny));
        // at the nodes (the shifted energy is interpolated in ln(ε + shift): between nodes the two tables differ by
        // the interpolation, at the nodes only by the conversions)
        let mut worst = 0.0f64;
        for k in 0..ny {
            for j in 0..nt {
                for i in 0..nr {
                    let (rho, y, z) = (t.axis(0, i).exp(), t.axis(1, j), t.axis(2, k));
                    let (p0, p1) = (t.pressure_at(rho, y, z), r.pressure_at(rho, y, z));
                    let (e0, e1) = (t.eps_at(rho, y, z), r.eps_at(rho, y, z));
                    worst = worst.max((p1 / p0 - 1.0).abs()).max((e1 / e0 - 1.0).abs());
                }
            }
        }
        assert!((r.shift() / (shift_cgs / c2) - 1.0).abs() < 1e-15);
        println!("stellarcollapse layout read back: largest relative difference of p, eps {worst:.1e}");
        assert!(worst < 1e-9, "{worst}");
        assert!((r.cold_ye(1e-5) - 0.1).abs() < 1e-12);
        std::fs::remove_dir_all(&dir).ok();
    }

    /// Damaged tables are refused with what is wrong and where: a value that is not a number in any data set, the axes in another order, derivatives of the
    /// wrong sign. A few nodes with an impossible speed of sound, as published tables have, are accepted.
    #[test]
    fn a_damaged_table_is_refused() {
        let t = ideal_gas(5.0 / 3.0, 1e-2, [9, 7, 5]).with_entropy(|_, _, _| 1.0);
        let dir = std::env::temp_dir().join(format!("nr_eos_damaged_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let (good, bad) = (dir.join("good.h5"), dir.join("bad.h5"));
        t.write_stellarcollapse(&good, 2.0e18).unwrap();
        let f = hdf5_pure::File::open(&good).unwrap();
        // the good table with the data set `name` changed
        let with = |name: &str, change: &dyn Fn(&mut Vec<f64>, &mut Vec<u64>)| {
            let mut b = hdf5_pure::FileBuilder::new();
            for p in ["pointsrho", "pointstemp", "pointsye"] {
                b.create_dataset(p).with_i32_data(&f.dataset(p).unwrap().read_i32().unwrap());
            }
            for d in ["logrho", "logtemp", "ye", "energy_shift", "logpress", "logenergy", "dpdrhoe", "dpderho", "mu_e", "mu_p", "mu_n", "Xn", "Xp", "entropy"] {
                let d_in = f.dataset(d).unwrap();
                let (mut v, mut shape) = (d_in.read_f64().unwrap(), d_in.shape().unwrap());
                if d == name {
                    change(&mut v, &mut shape);
                }
                b.create_dataset(d).with_f64_data(&v).with_shape(&shape);
            }
            std::fs::write(&bad, b.finish().unwrap()).unwrap();
            Table::read(&bad, 1e-3).map(|_| ()).map_err(|e| e.to_string())
        };
        with("", &|_, _| ()).unwrap();
        for d in ["logrho", "logtemp", "ye", "energy_shift", "logpress", "logenergy", "dpdrhoe", "dpderho", "mu_e", "mu_p", "mu_n", "Xn", "Xp", "entropy"] {
            for x in [f64::NAN, f64::INFINITY] {
                let e = with(d, &|v, _| *v.last_mut().unwrap() = x).unwrap_err();
                assert!(e.contains("bad.h5: the table is damaged") && e.contains(d), "{d}: {e}");
            }
        }
        let e = with("logpress", &|_, shape| shape.reverse()).unwrap_err();
        assert!(e.contains("logpress has the shape [9, 7, 5]") && e.contains("has [5, 7, 9]"), "{e}");
        let e = with("dpdrhoe", &|v, _| v.iter_mut().for_each(|x| *x = -1e3 * x.abs())).unwrap_err();
        assert!(e.contains("speed of sound") && e.contains("at 315 of its 315 points"), "{e}");
        with("dpdrhoe", &|v, _| v.iter_mut().take(30).for_each(|x| *x = -1e3 * x.abs())).unwrap();
        std::fs::remove_dir_all(&dir).ok();
    }
}

/// With a real table: `NR_EOS_TABLE=/path/LS220_….h5 cargo test --release -p roemer-core --lib
/// real_table -- --ignored --nocapture`. Reads it, prints its ranges and the cold slice, solves a TOV star and
/// recovers hot, moving states.
#[cfg(test)]
mod real {
    use super::*;
    use crate::hydro::eos::{Eos, Tabulated};
    use crate::hydro::fluid::Prim;

    #[test]
    #[ignore = "needs a stellarcollapse.org table: NR_EOS_TABLE=path"]
    fn real_table() {
        let Ok(path) = std::env::var("NR_EOS_TABLE") else { return };
        let t0 = std::time::Instant::now();
        let t = load(std::path::Path::new(&path), 0.01).unwrap();
        println!("{t:?} read in {:.1} s", t0.elapsed().as_secs_f64());
        let [(r0, r1), (tt0, tt1), (y0, y1)] = t.ranges();
        println!("rho {:.3e} .. {:.3e} g/cm^3, T {tt0:.3e} .. {tt1:.3e} MeV, Ye {y0} .. {y1}", r0 * DENSITY_UNIT_CGS, r1 * DENSITY_UNIT_CGS);
        for rho_cgs in [1e8, 1e11, 1e13, 1e14, 5e14, 1e15] {
            let rho = rho_cgs / DENSITY_UNIT_CGS;
            println!("cold slice at {rho_cgs:.0e} g/cm^3: Ye = {:.4}, p = {:.4e} dyn/cm^2, eps = {:.4e} erg/g", t.cold_ye(rho), t.cold_pressure(rho) * DENSITY_UNIT_CGS * C_CGS * C_CGS, t.cold_eps(rho) * C_CGS * C_CGS);
        }
        for (name, q) in [("ln p", Q_LNP), ("ln(eps + shift)", Q_LNE)] {
            let (mut n, mut worst, mut at) = (0, 0.0f64, (0, 0, 0));
            for k in 0..t.ny {
                for i in 0..t.nr {
                    let mut run = f64::NEG_INFINITY;
                    for j in 0..t.nt {
                        let v = t.node(q, i, j, k);
                        if v < run {
                            n += 1;
                            if run - v > worst {
                                worst = run - v;
                                at = (i, j, k);
                            }
                        }
                        run = run.max(v);
                    }
                }
            }
            println!("{name}: {n} nodes below the running maximum in T, largest drop {worst:.3e} at rho {:.3e} g/cm^3, T {:.3e} MeV, Ye {}", t.axis(0, at.0).exp() * DENSITY_UNIT_CGS, t.axis(1, at.1).exp(), t.axis(2, at.2));
        }
        let eos = Eos::Tabulated(Tabulated::new(t, 0.01, -1.0));
        for rho_c_cgs in [6e14, 8e14, 1e15] {
            let tov = crate::hydro::fluid3d::Tov::solve_eos(&eos, 0.0, rho_c_cgs / DENSITY_UNIT_CGS);
            println!("TOV rho_c = {rho_c_cgs:.1e} g/cm^3: M = {:.4} M_sun, R = {:.3} km, baryon mass {:.4}", tov.mass, tov.radius * super::super::LENGTH_UNIT_CGS / 1e5, tov.rest_mass);
        }
        let mut worst = 0.0f64;
        let (mut n, mut skipped) = (0, 0);
        for rho_cgs in [1e9, 1e12, 1e14, 8e14] {
            for temp in [0.05f64, 1.0, 10.0, 50.0] {
                for ye in [0.05, 0.25, 0.45] {
                    let rho = rho_cgs / DENSITY_UNIT_CGS;
                    let p = t.pressure_at(rho, temp.ln(), ye);
                    // where the table's ε at T lies below its ε at T_min (a non-monotone ε(T), 0.07 % of LS220's nodes,
                    // near 10¹⁴ g/cm³ at low Y_e) the inversion gives T_min, as GRHayL's does: not a round trip
                    let tmin = t.axis(1, 0);
                    if t.eps_at(rho, temp.ln(), ye) <= t.eps_at(rho, tmin, ye) && temp.ln() > tmin {
                        skipped += 1;
                        continue;
                    }
                    for v in [0.0, 0.3, -0.8] {
                        let q = Prim { rho, v, p };
                        let h = eos.enthalpy_t(rho, p, ye, temp.ln());
                        let w2 = 1.0 / (1.0 - v * v);
                        let d = rho * w2.sqrt();
                        let u = crate::hydro::fluid::Cons { d, s: rho * h * w2 * v, tau: rho * h * w2 - p - d };
                        let r = eos.to_prim_with_floor_y(&u, 0.0, 0.0, ye).unwrap();
                        let e = (r.rho / q.rho - 1.0).abs().max((r.p / p - 1.0).abs()).max((r.v - v).abs());
                        if e > 1e-8 {
                            println!("rho {rho_cgs:e} T {temp} Ye {ye} v {v}: recovered rho/rho {:e}, p {:e} (want {p:e}), v {}", r.rho / q.rho, r.p, r.v);
                        }
                        worst = worst.max(e);
                        n += 1;
                    }
                }
            }
        }
        println!("{n} recoveries: largest relative error {worst:.2e} ({skipped} states skipped: eps below eps(T_min))");
        assert!(worst < 1e-8);
        // a 1.5 M_sun star of the table on two levels (h = 0.6, 0.3), Cowling, to t = 3
        use crate::hydro::fluid_tree::FluidTree;
        use crate::mesh::refinement_tree::RefinedTree;
        use crate::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
        let tov = crate::hydro::fluid3d::Tov::solve_eos(&eos, 0.0, 8e14 / DENSITY_UNIT_CGS);
        let mut tree = RefinedTree::new(vec![vec![(Z4cGrid::new(41, 0.6, Z4cBoundary::Sommerfeld), [0.0; 3])], vec![(Z4cGrid::new(41, 0.3, Z4cBoundary::Sommerfeld), [0.0; 3])]]).unwrap();
        tree.fill_from_adm(|x| tov.at(x).0);
        let mut f = FluidTree::new(tree, crate::hydro::fluid_options::FluidOptions::new(eos, 1e-10), |x| tov.at(x).1, crate::spacetime::z4c::Z4cParams::default(), 0.1, true).unwrap();
        let (rho0, m0, y0) = (f.density_at([0.0; 3]), f.rest_mass(), f.total_ye());
        let t1 = std::time::Instant::now();
        let mut dev = 0.0f64;
        for _ in 0..20 {
            f.step(0.15).unwrap();
            dev = dev.max((f.density_at([0.0; 3]) / rho0 - 1.0).abs());
        }
        let (m1, y1) = (f.rest_mass(), f.total_ye());
        println!(
            "LS220 star M = {:.4}, two levels, Cowling, to t = 3 ({:.0} s): max |rho_c/rho_c(0) - 1| = {dev:.2e}, rest mass {:.1e}, integral of D Ye {:.1e}",
            tov.mass,
            t1.elapsed().as_secs_f64(),
            m1 / m0 - 1.0,
            y1 / y0 - 1.0
        );
        assert!(dev < 0.02);
    }
}
