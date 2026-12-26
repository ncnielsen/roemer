//! Binary-neutron-star initial data imported from FUKA: `[initial_data] kind = "fuka"`.
//!
//! FUKA (Papenfort, Tootle, Grandclément, Most & Rezzolla 2021, PRD 104, 024057, arXiv:2103.09911;
//! <https://github.com/FUKA-ID/fuka>, 3.0; 2.4.5 at <https://bitbucket.org/fukaws/fuka>) solves the XCTS equations
//! with the KADATH spectral library and keeps its solutions as spectral coefficients (an `ID.info` configuration
//! and an `ID.dat` of fields). Its exporters evaluate them at any Cartesian points for evolution codes (the
//! Einstein Toolkit's `KadathImporter` thorn, the Python tools):
//! `Kadath::FUKA_Solvers::CFMS_BNS_Exporter::export_pointwise(x, y, z)` in
//! `include/FUKA_Solvers/BNS_XCTS/utilities/BNS_XCTS_exporter.hpp` (3.0; `include/Solvers/bns_xcts/bns_exporter.hpp`
//! in 2.4.5) gives α, β^i, γ_ij = ψ⁴δ_ij, K_ij = ψ⁴Ã_ij (maximal slicing, K = 0), ρ, ε, p (from the log-enthalpy
//! through FUKA's EOS) and the Eulerian velocity v^i (Valencia), in FUKA's units
//! (G = c = M_sun = 1 with the Cactus constants of `include/EOS/standalone/margherita.hh`), at points in the
//! evolution's coordinates, whose origin the exporter fixes ([`kadath_point`]): FUKA 3.0's is the binary's centre
//! of mass, the evolution point (x, y, z) being Kadath's (x − com, y + comy, z); 2.x's exporter took
//! (x − com, y − comy, z) (the sign of the y shift was wrong there, FUKA 3.0's release notes, "Exporter origin").
//! The software's origin is the exporter's: the points of the run are the evolution points, and the stars' centres
//! in the values file and from `fuka-export --centres` are in the same frame. The import follows LORENE's
//! ([`crate::initial_data::lorene`]):
//!
//! 1. `roemer fuka-points FILE.toml` writes every grid point (and cell centre) of the run's initial boxes, in km
//!    with the IAU's G M_sun ([`km_per_unit`]);
//! 2. `tools/fuka-export` (built against FUKA) evaluates the data set there and writes the values file below;
//! 3. the run reads it ([`RawFuka::read`], [`RawFuka::to_data`]: converted to the software's units) into a
//!    [`LoreneData`], so that the spacetime, the boxes that follow the stars and the masses are set up exactly as
//!    for LORENE.
//!
//! The equation of state of the evolution is the run file's (a stellarcollapse table in `[fluid.eos]`, a
//! piecewise polytrope, or a Γ-law), which must be FUKA's: [`adopt_eos`] compares the data's ρ, ε, p (and Y_e
//! when FUKA states it) with it, evaluated as FUKA evaluates it (for `grhayl_eos_tabulated`, GRHayL's 1D lookup of
//! the cold slice, [`eos_mismatch`]), and refuses a mismatch above `eos_tolerance`, then starts the fluid on the EOS's
//! own cold (β-equilibrated) pressure at the data's density, so that the stars begin in the evolution's
//! equilibrium. A table's cells then take Y_e of its cold slice in β-equilibrium and T from the pressure, as the
//! TOV stars of a table do ([`crate::hydro::fluid_cells`]).
//!
//! The values file (`NRFVAL02`, little-endian): the magic, u64 n, f64 km per unit of the points file (echoed),
//! FUKA's units (3 × f64: length [cm], time [s], density [g/cm³]), [`N_SCALARS`] scalars (see [`RawFuka`]; files
//! `NRFVAL01` of the first exporter have the first 26, without FUKA's version, and are still read), three
//! strings (u64 length + bytes: FUKA's EOS type, its EOS file, the ID's .info file), then [`N_ARRAYS`] arrays of n
//! f64: x, y, z [km, as in the points file], α, β^x, β^y, β^z, γ_xx, γ_xy, γ_xz, γ_yy, γ_yz, γ_zz, K_xx, K_xy, K_xz,
//! K_yy, K_yz, K_zz [1/FUKA's length], ρ, ε, p [FUKA's density unit; ε in c²], v^x, v^y, v^z, Y_e (NaN where FUKA
//! does not state it).

use crate::hydro::eos::Eos;
use crate::initial_data::lorene::{read_points, Cursor, LoreneData, LoreneInfo, ImportedPoint};
use std::path::Path;

const VALUES_MAGIC: &[u8; 8] = b"NRFVAL02";
/// The values files before FUKA's version was in the header (the 2.x exporter; still read).
const VALUES_MAGIC_01: &[u8; 8] = b"NRFVAL01";

/// The scalars of a values file.
pub const N_SCALARS: usize = 27;
/// The scalars of a values file of format `NRFVAL01` (no version).
const N_SCALARS_01: usize = 26;

/// FUKA's version as the values file states it: major × 10000 + minor × 100 + patch (`FUKA_VERSION_*` of
/// `fuka_version.hpp`, FUKA 3.0 and later); 20000 for the 2.x series (no version macros), NaN for files of
/// format `NRFVAL01` (written by the exporter built against 2.4.5).
pub fn version_text(code: f64) -> String {
    if !code.is_finite() {
        return "2.x (a values file without the version)".into();
    }
    let c = code as u64;
    match (c / 10000, (c / 100) % 100, c % 100) {
        (2, 0, 0) => "2.x".into(),
        (a, b, p) => format!("{a}.{b}.{p}"),
    }
}

/// Whether the exporter of FUKA `version` (as [`version_text`]) puts the evolution's origin at the centre of mass
/// (3.0 and later), rather than at Kadath's (−com, −comy) (2.x, whose files may not state the version).
pub fn origin_at_centre_of_mass(version: f64) -> bool {
    version.is_finite() && version >= 30000.0
}

/// The point of Kadath's frame (FUKA's solution) at the evolution point `x` (the points' frame), as the exporter of
/// FUKA `version` evaluates it: (x − com, y + comy, z) from 3.0, (x − com, y − comy, z) before
/// (`CFMS_BNS_Exporter::interpolate_pointwise`). FUKA's stars lie on Kadath's x axis.
pub fn kadath_point(x: [f64; 3], com: f64, comy: f64, version: f64) -> [f64; 3] {
    let sy = if origin_at_centre_of_mass(version) { 1.0 } else { -1.0 };
    [x[0] - com, x[1] + sy * comy, x[2]]
}
/// The arrays of a values file.
pub const N_ARRAYS: usize = 26;

/// FUKA's unit of length in cm: 1 / `Margherita_constants::LENGTHGF` (the Cactus value of G M_sun/c²).
pub const FUKA_LENGTH_CM: f64 = 1.0 / 6.77269222552442e-06;
/// FUKA's unit of time in s: 1 / `TIMEGF`.
pub const FUKA_TIME_S: f64 = 1.0 / 2.03040204956746e05;
/// FUKA's unit of density in g/cm³: `INVRHOGF`.
pub const FUKA_DENSITY_CGS: f64 = 6.17714470405638e17;

/// The software's unit of length in km for the points of `fuka-export`: G M_sun / c² with the IAU's G M_sun, the
/// unit of the tabulated EOS ([`crate::hydro::eos::LENGTH_UNIT_CGS`]).
pub fn km_per_unit() -> f64 {
    crate::hydro::eos::LENGTH_UNIT_CGS / 1e5
}

/// What FUKA states besides the fields (in the software's units).
#[derive(Clone, Debug, PartialEq)]
pub struct FukaInfo {
    /// FUKA's EOS: its type (`Cold_PWPoly`, `Cold_Table`, `grhayl_eos_tabulated`, `grhayl_eos_hybrid`) and file.
    pub eos_type: String,
    pub eos_file: String,
    /// The stars' ADM masses in isolation (FUKA's `madm`; their sum is FUKA's "total mass M_inf").
    pub isolated_adm: [f64; 2],
    /// The stars' dimensionless spins.
    pub chi: [f64; 2],
    /// FUKA's `com` and `comy` (NaN `comy` read as 0): the evolution point (x, y, z) is Kadath's
    /// [`kadath_point`]; with FUKA 3.0 the software's origin is the binary's centre of mass, Kadath's (−com, comy).
    pub com: [f64; 2],
    /// FUKA's version (as [`version_text`]), which fixes the origin's convention.
    pub version: f64,
    /// The temperature of FUKA's β-equilibrated slice (`T_beta` of a stellarcollapse table), MeV; NaN otherwise.
    pub t_beta: f64,
    /// Whether the values carry Y_e (FUKA with GRHayL and a stellarcollapse table).
    pub has_ye: bool,
    /// FUKA's units over the software's: length, density, mass.
    pub unit_ratios: [f64; 3],
    /// The comparison with the evolution's EOS ([`adopt_eos`]); empty until then.
    pub eos_check: String,
}

/// What `fuka-export` writes, in FUKA's units: for tests, a synthetic data set in the same format.
#[derive(Clone, Debug, PartialEq)]
pub struct RawFuka {
    /// The km per unit of the points file, echoed.
    pub km_per_unit: f64,
    /// FUKA's units: length [cm], time [s], density [g/cm³].
    pub units: [f64; 3],
    /// distance, global_omega, com, comy, madm1, madm2 (isolated), mb1, mb2 (baryon masses), chi1, chi2, the
    /// binary's ADM mass (the surface integral at infinity; NaN if not computed), T_beta [MeV] (NaN unless a
    /// stellarcollapse table), the centres x, y, z of star 1 and of star 2, the coordinate radii of star 1
    /// (towards the companion, along y, along z, away from it) and of star 2, FUKA's version ([`version_text`];
    /// NaN in files of format `NRFVAL01`); FUKA's units, the centres in the frame of the points (the exporter's
    /// evolution coordinates, [`kadath_point`]).
    pub scalars: [f64; N_SCALARS],
    pub eos_type: String,
    pub eos_file: String,
    pub info_file: String,
    /// The arrays of the format, in order.
    pub arrays: Vec<Vec<f64>>,
}

/// Whether `path` is a values file of `fuka-export` (its magic).
pub fn is_fuka_values(path: &Path) -> bool {
    use std::io::Read;
    let mut m = [0u8; 8];
    std::fs::File::open(path).and_then(|mut f| f.read_exact(&mut m)).is_ok() && (&m == VALUES_MAGIC || &m == VALUES_MAGIC_01)
}

impl RawFuka {
    /// Write in `fuka-export`'s format (`NRFVAL01`, without the version, when the version is NaN).
    pub fn write(&self, path: &Path) -> Result<(), String> {
        let n = self.arrays[0].len();
        let old = self.scalars[N_SCALARS - 1].is_nan();
        let mut b = Vec::new();
        b.extend_from_slice(if old { VALUES_MAGIC_01 } else { VALUES_MAGIC });
        b.extend_from_slice(&(n as u64).to_le_bytes());
        let scalars = &self.scalars[..if old { N_SCALARS_01 } else { N_SCALARS }];
        for v in [self.km_per_unit].iter().chain(&self.units).chain(scalars) {
            b.extend_from_slice(&v.to_le_bytes());
        }
        for s in [&self.eos_type, &self.eos_file, &self.info_file] {
            b.extend_from_slice(&(s.len() as u64).to_le_bytes());
            b.extend_from_slice(s.as_bytes());
        }
        assert_eq!(self.arrays.len(), N_ARRAYS);
        for a in &self.arrays {
            assert_eq!(a.len(), n);
            for v in a {
                b.extend_from_slice(&v.to_le_bytes());
            }
        }
        std::fs::write(path, b).map_err(|e| format!("{}: {e}", path.display()))
    }

    /// Read a values file of `fuka-export`.
    /// An error is a [`crate::Error::InitialData`].
    pub fn read(path: &Path) -> crate::Result<Self> {
        Self::read_s(path).map_err(crate::Error::initial_data)
    }

    fn read_s(path: &Path) -> Result<Self, String> {
        let bytes = std::fs::read(path).map_err(|e| format!("{}: {e} (make it with roemer fuka-points and fuka-export: see the guide)", path.display()))?;
        let bad = format!("{}: truncated or not a values file of fuka-export", path.display());
        let mut c = Cursor { bytes: &bytes, at: 0 };
        let n_scalars = match c.take(8).ok_or_else(|| bad.clone())? {
            m if m == VALUES_MAGIC => N_SCALARS,
            m if m == VALUES_MAGIC_01 => N_SCALARS_01,
            _ => return Err(bad),
        };
        let n = c.u64().ok_or_else(|| bad.clone())? as usize;
        let km_per_unit = c.f64().ok_or_else(|| bad.clone())?;
        let mut units = [0.0; 3];
        for v in units.iter_mut() {
            *v = c.f64().ok_or_else(|| bad.clone())?;
        }
        let mut scalars = [f64::NAN; N_SCALARS];
        for v in scalars.iter_mut().take(n_scalars) {
            *v = c.f64().ok_or_else(|| bad.clone())?;
        }
        let mut text = || -> Option<String> {
            let len = c.u64()? as usize;
            Some(String::from_utf8_lossy(c.take(len)?).to_string())
        };
        let (eos_type, eos_file, info_file) = (text().ok_or_else(|| bad.clone())?, text().ok_or_else(|| bad.clone())?, text().ok_or_else(|| bad.clone())?);
        let mut arrays = Vec::with_capacity(N_ARRAYS);
        for _ in 0..N_ARRAYS {
            let s = c.take(8 * n).ok_or_else(|| bad.clone())?;
            arrays.push(s.chunks_exact(8).map(|b| f64::from_le_bytes(b.try_into().unwrap())).collect());
        }
        if c.at != bytes.len() {
            return Err(format!("{}: {} bytes after the data", path.display(), bytes.len() - c.at));
        }
        Ok(Self { km_per_unit, units, scalars, eos_type, eos_file, info_file, arrays })
    }

    /// Convert to the software's units ([`LoreneData`] with [`FukaInfo`]): lengths by FUKA's unit over the
    /// software's (G M_sun/c² of the points file), densities and pressures by the density units, masses by the mass
    /// units (FUKA's Cactus constants against the IAU's G M_sun: 7 × 10⁻⁵ in length, 3 × 10⁻⁴ in density); the
    /// points from the echoed km exactly as `roemer fuka-points` wrote them.
    #[allow(clippy::needless_range_loop)] // p indexes all the arrays
    pub fn to_data(&self) -> Result<LoreneData, String> {
        let ours_cm = self.km_per_unit * 1e5;
        if ((ours_cm / crate::hydro::eos::LENGTH_UNIT_CGS) - 1.0).abs() > 1e-12 {
            return Err(format!(
                "the points were written with {} km per unit, not the {} of this version (G M_sun / c^2 with the IAU's G M_sun): write them again with roemer fuka-points",
                self.km_per_unit,
                km_per_unit()
            ));
        }
        let [l_f, t_f, d_f] = self.units;
        if !(l_f > 0.0 && t_f > 0.0 && d_f > 0.0) || ((l_f / t_f) / crate::hydro::eos::C_CGS - 1.0).abs() > 1e-6 {
            return Err(format!("FUKA's units (length {l_f} cm, time {t_f} s, density {d_f} g/cm^3) are not those of G = c = M_sun = 1"));
        }
        let lam = l_f / ours_cm;
        let rho_r = d_f / crate::hydro::eos::DENSITY_UNIT_CGS;
        let mass_r = rho_r * lam * lam * lam;
        let s = &self.scalars;
        let (com, comy, version) = (s[2], if s[3].is_nan() { 0.0 } else { s[3] }, s[26]);
        // the centres in Kadath's frame lie on its x axis: the header's frame is the exporter's of that version
        for k in 0..2 {
            let q = kadath_point([s[12 + 3 * k], s[13 + 3 * k], s[14 + 3 * k]], com, comy, version);
            if q[1].abs().max(q[2].abs()) > 1e-9 * s[0].abs().max(1.0) {
                return Err(format!(
                    "{}: the centre of star {} ({}, {}, {}) is not on FUKA's x axis with com = {com}, comy = {comy} and the origin of FUKA {}'s exporter (Kadath point ({}, {}, {})): the header's centres and the version disagree",
                    self.info_file,
                    k + 1,
                    s[12 + 3 * k],
                    s[13 + 3 * k],
                    s[14 + 3 * k],
                    version_text(version),
                    q[0],
                    q[1],
                    q[2]
                ));
            }
        }
        let centres = [[s[12] * lam, s[13] * lam, s[14] * lam], [s[15] * lam, s[16] * lam, s[17] * lam]];
        let has_ye = self.arrays[25].iter().any(|y| y.is_finite());
        let info = LoreneInfo {
            eos_names: [self.eos_type.clone(), self.eos_file.clone()],
            gamma: f64::NAN,
            k: f64::NAN,
            omega: s[1] / lam,
            separation: s[0] * lam,
            separation_barycentres: s[0] * lam,
            baryon_masses: [s[6] * mass_r, s[7] * mass_r],
            adm_mass: s[10] * mass_r,
            angular_momentum: f64::NAN,
            radii: [[s[18] * lam, s[19] * lam, s[20] * lam, s[21] * lam], [s[22] * lam, s[23] * lam, s[24] * lam, s[25] * lam]],
            centres: Some(centres),
            data_file: self.info_file.clone(),
            fuka: Some(FukaInfo {
                eos_type: self.eos_type.clone(),
                eos_file: self.eos_file.clone(),
                isolated_adm: [s[4] * mass_r, s[5] * mass_r],
                chi: [s[8], s[9]],
                com: [com * lam, comy * lam],
                version,
                t_beta: s[11],
                has_ye,
                unit_ratios: [lam, rho_r, mass_r],
                eos_check: String::new(),
            }),
        };
        let a = &self.arrays;
        let n = a[0].len();
        let km = self.km_per_unit;
        let mut points = Vec::with_capacity(n);
        let mut samples = Vec::with_capacity(n);
        for p in 0..n {
            points.push([a[0][p] / km, a[1][p] / km, a[2][p] / km]);
            let (rho, eps, pr) = (a[19][p] * rho_r, a[20][p], a[21][p] * rho_r);
            samples.push(ImportedPoint {
                alpha: a[3][p],
                beta: [a[4][p], a[5][p], a[6][p]],
                g: std::array::from_fn(|c| a[7 + c][p]),
                k: std::array::from_fn(|c| a[13 + c][p] / lam),
                rho,
                // FUKA cuts its fields where the enthalpy is 1 (ρ = ε = p = 0 outside the stars)
                eps: if rho > 0.0 { eps } else { 0.0 },
                p: pr,
                v: [a[22][p], a[23][p], a[24][p]],
                ye: a[25][p],
            });
        }
        LoreneData::from_parts(info, &points, samples)
    }

    /// A synthetic data set, for tests without FUKA: what `fuka-export` would write at the points of the file
    /// `points` (of [`crate::initial_data::lorene::write_points_in`] with [`km_per_unit`]) for TOV stars of the equation of state
    /// `eos` (each at its position and moving with its velocity, boosted and superposed as `kind = "stars"` sets
    /// them up, [`crate::hydro::fluid_tree::stars::superposed`]), in FUKA's units and conventions: ρ, ε and p of the
    /// cold slice, Y_e of its β-equilibrium for a table (as FUKA with GRHayL states it; with `eos_type`
    /// `grhayl_eos_tabulated` and a table, p, ε and Y_e as FUKA computes them, through GRHayL's 1D lookup,
    /// [`crate::hydro::eos::tabulated::Table::cold_grhayl_lookup`]). The header: the stars'
    /// separation, rest masses, isolated masses (the TOV masses), centres and isotropic radii, Ω = 0; the ADM mass
    /// the sum of the stars' masses; `eos_type` and the table's cold temperature as FUKA would state them; FUKA
    /// 3.0.0 with `com` = 0 and `comy` = −y of the stars (on a line parallel to the x axis, as FUKA's stars lie on
    /// Kadath's x axis, [`kadath_point`]).
    pub fn synthetic_binary(points: &Path, stars: &[crate::hydro::fluid_tree::stars::MovingStar], eos: &Eos, eos_type: &str) -> Result<Self, String> {
        if stars.len() != 2 {
            return Err("a synthetic binary: two stars".into());
        }
        let (km, n, xyz) = read_points(points)?;
        let lam = FUKA_LENGTH_CM / (km * 1e5);
        let rho_r = FUKA_DENSITY_CGS / crate::hydro::eos::DENSITY_UNIT_CGS;
        let mass_r = rho_r * lam * lam * lam;
        let grhayl = eos_type == "grhayl_eos_tabulated";
        let mut arrays: Vec<Vec<f64>> = (0..N_ARRAYS).map(|_| Vec::with_capacity(n)).collect();
        for i in 0..n {
            let xk = [xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]];
            let ((g, kij, alpha, beta), q) = crate::hydro::fluid_tree::stars::superposed(stars, xk.map(|v| v / km));
            let inside = q[0] > 0.0;
            let (eps, ye, p) = match (cold_ye(eos, q[0]), eos) {
                _ if !inside => (0.0, f64::NAN, q[4]),
                (Some(_), Eos::Tabulated(t)) if grhayl => {
                    let (p, e, ye) = t.table.cold_grhayl_lookup(q[0]);
                    (e, ye, p)
                }
                (Some(ye), _) => (cold_of(eos, q[0]).expect("an EOS with a β-equilibrium has a cold slice").1, ye, q[4]),
                (None, _) => (eos.eps(q[0], q[4]), f64::NAN, q[4]),
            };
            let row: Vec<f64> = xk
                .iter()
                .copied()
                .chain([alpha])
                .chain(beta)
                .chain(g)
                .chain(kij.map(|k| k * lam))
                .chain([q[0] / rho_r, eps, p / rho_r])
                .chain([q[1], q[2], q[3], ye])
                .collect();
            for (a, val) in arrays.iter_mut().zip(row) {
                a.push(val);
            }
        }
        let (a, b) = (stars[0].position, stars[1].position);
        let d = (0..3).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>().sqrt() / lam;
        let (r1, r2) = (stars[0].tov.radius_isotropic / lam, stars[1].tov.radius_isotropic / lam);
        let (m1, m2) = (stars[0].tov.mass / mass_r, stars[1].tov.mass / mass_r);
        let t_beta = cold_temperature(eos).unwrap_or(f64::NAN);
        let mut scalars = [0.0; N_SCALARS];
        let head = [d, 0.0, 0.0, 0.0 - a[1] / lam, m1, m2, stars[0].tov.rest_mass / mass_r, stars[1].tov.rest_mass / mass_r, 0.0, 0.0, m1 + m2, t_beta];
        scalars[..12].copy_from_slice(&head);
        for k in 0..3 {
            scalars[12 + k] = a[k] / lam;
            scalars[15 + k] = b[k] / lam;
        }
        scalars[18..22].fill(r1);
        scalars[22..26].fill(r2);
        scalars[26] = 30000.0;
        Ok(RawFuka {
            km_per_unit: km,
            units: [FUKA_LENGTH_CM, FUKA_TIME_S, FUKA_DENSITY_CGS],
            scalars,
            eos_type: eos_type.into(),
            eos_file: "synthetic".into(),
            info_file: "synthetic-fuka-binary.info".into(),
            arrays,
        })
    }
}

// What the import needs of the evolution's equation of state, in four functions so that the import stays
// independent of how an EOS is represented. Each kind of EOS answers in each of them; the tabulated nuclear EOS
// (roadmap 0.10, ported separately) adds its arm to each: its cold, β-equilibrated slice (`cold_pressure`,
// `cold_eps`), `cold_ye`, the slice's temperature `t_cold` (FUKA's `T_beta`) and the table's highest density.

/// The evolution EOS's cold pressure and specific internal energy at ρ: a piecewise polytrope's cold part (a
/// table: its cold β-equilibrated slice); None for the Γ-law (which has no cold slice of its own: there the data's
/// pressure is checked against (Γ − 1)ρε, as LORENE's).
fn cold_of(eos: &Eos, rho: f64) -> Option<(f64, f64)> {
    match eos {
        Eos::Tabulated(t) => Some((t.table.cold_pressure(rho), t.table.cold_eps(rho))),
        Eos::Hybrid(h) => {
            let (p, e, _) = h.cold.cold(rho);
            Some((p, e))
        }
        Eos::GammaLaw(_) => None,
    }
}

/// Y_e of the evolution EOS's β-equilibrium at ρ on its cold slice (a table's); None for EOSs without Y_e.
fn cold_ye(eos: &Eos, rho: f64) -> Option<f64> {
    match eos {
        Eos::Tabulated(t) => Some(t.table.cold_ye(rho)),
        Eos::Hybrid(_) | Eos::GammaLaw(_) => None,
    }
}

/// The temperature of the evolution EOS's cold slice in MeV (a table's `cold_temperature`, to be FUKA's
/// `T_beta`); None for EOSs without temperature.
fn cold_temperature(eos: &Eos) -> Option<f64> {
    match eos {
        Eos::Tabulated(t) => Some(t.table.t_cold),
        Eos::Hybrid(_) | Eos::GammaLaw(_) => None,
    }
}

/// The highest density the evolution's EOS covers (a table's); None: no limit.
fn highest_density(eos: &Eos) -> Option<f64> {
    match eos {
        Eos::Tabulated(t) => Some(t.table.ranges()[0].1),
        Eos::Hybrid(_) | Eos::GammaLaw(_) => None,
    }
}

/// Whether FUKA evaluated the data's EOS through GRHayL's 1D lookup of a table's cold slice (`eos_type`
/// `grhayl_eos_tabulated`) and the evolution's EOS is a table, so that [`eos_mismatch`] compares the data with
/// that lookup of the table ([`crate::hydro::eos::tabulated::Table::cold_grhayl_lookup`]).
fn grhayl_lookup(d: &LoreneData, eos: &Eos) -> bool {
    matches!(eos, Eos::Tabulated(_)) && d.info.fuka.as_ref().is_some_and(|f| f.eos_type == "grhayl_eos_tabulated")
}

/// Closer than this to a density cell's middle (in cells) round-off in FUKA's density decides which of the two nodes
/// GRHayL's lookup takes. At a kink of the slice the pressure jumps there, so FUKA's inversion to the density puts
/// many points onto the middle: in the frontier reproduction's data (APRLDP, 20 Dec 2026) 312 of 279 222 points, all within
/// 2.5e-11 cells, differed by 4.3e-2 in p from the one node's line and by 7e-9 from the other's.
const NODE_TIE: f64 = 1e-9;

/// The comparison of the data with the evolution's EOS over the points above 10⁻³ of the largest density (near
/// the surfaces a table's interpolation and FUKA's enthalpy cut differ more, and the mass there is negligible):
/// the largest relative difference of the pressures, the largest |Δε| (c²) and, when the data state it, |ΔY_e|.
/// The EOS is evaluated as FUKA evaluates it: for `grhayl_eos_tabulated` with a table, FUKA's p, ε and Y_e come
/// from GRHayL's 1D lookup of the cold slice (p and Y_e from the nearest density node's right-hand cell, an
/// extrapolation over up to half a cell; [`crate::hydro::eos::tabulated::Table::cold_grhayl_lookup`]), here of the
/// evolution table's slice; otherwise the EOS's own cold slice ([`eos_mismatch_raw`]). Within [`NODE_TIE`] of a
/// density cell's middle either of the two nodes is accepted.
pub fn eos_mismatch(d: &LoreneData, eos: &Eos) -> (f64, f64, f64) {
    mismatch(d, eos, grhayl_lookup(d, eos))
}

/// [`eos_mismatch`] against the evolution EOS's own cold slice (interpolated as the evolution does), also for
/// `grhayl_eos_tabulated` (reported beside the check as information).
pub fn eos_mismatch_raw(d: &LoreneData, eos: &Eos) -> (f64, f64, f64) {
    mismatch(d, eos, false)
}

/// The larger of the two, or NaN if either is (`f64::max` passes over it: a comparison that gives no number would count
/// as agreement).
fn larger(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() { f64::NAN } else { a.max(b) }
}

fn mismatch(d: &LoreneData, eos: &Eos, grhayl: bool) -> (f64, f64, f64) {
    let rho_max = d.rho_max();
    let (mut dp, mut de, mut dy) = (0.0f64, 0.0f64, 0.0f64);
    for s in d.samples.iter().filter(|s| s.rho > 1e-3 * rho_max) {
        let (p, e, ye) = match (grhayl, eos) {
            (true, Eos::Tabulated(t)) => {
                let one = t.table.cold_grhayl_lookup(s.rho);
                let (p, e, ye) = match t.table.cold_grhayl_other_node(s.rho, NODE_TIE) {
                    Some(other) if (s.p - other.0).abs() < (s.p - one.0).abs() => other,
                    _ => one,
                };
                (p, e, Some(ye))
            }
            _ => match cold_of(eos, s.rho) {
                Some((p, e)) => (p, e, cold_ye(eos, s.rho)),
                None => {
                    let Eos::GammaLaw(g) = eos else { unreachable!() };
                    ((g.gamma - 1.0) * s.rho * s.eps, s.eps, None)
                }
            },
        };
        dp = larger(dp, ((s.p - p) / p).abs());
        de = larger(de, (s.eps - e).abs());
        if let (Some(ye), true) = (ye, s.ye.is_finite()) {
            dy = larger(dy, (s.ye - ye).abs());
        }
    }
    (dp, de, dy)
}

/// The evolution's equation of state for FUKA data (`spec`: the run file's), the data checked against it: the
/// pressures within `eos_tolerance` ([`eos_mismatch`]), a table's cold temperature FUKA's `T_beta`; then each
/// point's pressure set to the EOS's cold pressure at its density (the Γ-law keeps the data's), so that the stars
/// start in the evolution's equilibrium. The comparison is kept in [`FukaInfo::eos_check`].
pub fn adopt_eos(d: &mut LoreneData, spec: &crate::run::runfile::FukaSpec) -> Result<Eos, String> {
    let eos = match &spec.eos {
        Some(e) => e.build()?,
        None => Eos::GammaLaw(crate::hydro::eos::GammaLaw { gamma: spec.gamma }),
    };
    let info = d.info.fuka.clone().expect("FUKA data");
    if let Some(t_cold) = cold_temperature(&eos)
        && info.t_beta.is_finite()
        && ((info.t_beta - t_cold) / t_cold).abs() > 1e-6
    {
        return Err(format!(
            "FUKA's β-equilibrium is at T_beta = {} MeV, the run file's cold slice at {t_cold} MeV ([fluid.eos] cold_temperature): use the same temperature",
            info.t_beta
        ));
    }
    if let Some(r1) = highest_density(&eos)
        && d.rho_max() > r1
    {
        return Err(format!("the data's largest density {:.4e} lies above the equation of state's highest {r1:.4e}", d.rho_max()));
    }
    let (dp, de, dy) = eos_mismatch(d, &eos);
    let ye_text = |dy: f64| if info.has_ye { format!(", of Ye {dy:.2e}") } else { String::new() };
    let check = if grhayl_lookup(d, &eos) {
        let (rp, re, ry) = eos_mismatch_raw(d, &eos);
        format!(
            "FUKA's EOS {} ({}) against the evolution's ({}) as FUKA evaluates it (FUKA's tabulated p and Ye come from GRHayL's 1D lookup of the cold slice, which interpolates from the nearest density node's cell, not the left one's; epsilon by bisection): largest relative difference of the pressure {dp:.2e}, of epsilon {de:.2e}{} (points above 1e-3 of the largest density); against the evolution's own cold slice: pressure {rp:.2e}, epsilon {re:.2e}{}",
            info.eos_type,
            info.eos_file,
            eos.describe(),
            ye_text(dy),
            ye_text(ry)
        )
    } else {
        format!(
            "FUKA's EOS {} ({}) against the evolution's ({}): largest relative difference of the pressure {dp:.2e}, of epsilon {de:.2e}{} (points above 1e-3 of the largest density)",
            info.eos_type,
            info.eos_file,
            eos.describe(),
            ye_text(dy)
        )
    };
    if dp.is_nan() || dp > spec.eos_tolerance {
        return Err(format!("{check}: above eos_tolerance = {} — not the same equation of state", spec.eos_tolerance));
    }
    // (the fluid starts on its own equation of state, so ε and Y_e then differ from the data's: said, not refused)
    let beyond: Vec<String> = [("epsilon", de), ("Ye", dy)].iter().filter(|(_, v)| v.is_nan() || *v > spec.eos_tolerance).map(|(n, v)| format!("{n} by {v:.2e}")).collect();
    let check = if beyond.is_empty() { check } else { format!("{check}; warning: beyond eos_tolerance = {}: {}", spec.eos_tolerance, beyond.join(" and ")) };
    for s in d.samples.iter_mut() {
        if s.rho > 0.0
            && let Some((p, _)) = cold_of(&eos, s.rho)
        {
            s.p = p;
        }
    }
    if let Some(f) = d.info.fuka.as_mut() {
        f.eos_check = check;
    }
    Ok(eos)
}

/// One line for `roemer check` and the output's attributes.
pub fn describe(d: &LoreneData) -> String {
    let i = &d.info;
    let f = i.fuka.as_ref().expect("FUKA data");
    let c = i.centres.unwrap_or_default();
    format!(
        "FUKA binary neutron star from '{}' (FUKA {}, origin {}): EOS {} ({}{}), separation {:.4} ({:.2} km), centres ({:.5}, {:.5}, {:.5}) and ({:.5}, {:.5}, {:.5}), Omega = {:.6}, baryon masses {:.5} + {:.5}, isolated ADM masses {:.5} + {:.5} (M_inf {:.5}), M_ADM = {:.5}, spins {} and {}, {} points{}",
        i.data_file,
        version_text(f.version),
        if origin_at_centre_of_mass(f.version) {
            format!("at the centre of mass, Kadath's ({:.5}, {:.5})", -f.com[0], f.com[1])
        } else {
            format!("at Kadath's ({:.5}, {:.5})", -f.com[0], -f.com[1])
        },
        f.eos_type,
        f.eos_file,
        if f.t_beta.is_finite() { format!(", T_beta = {:.6} MeV", f.t_beta) } else { String::new() },
        i.separation,
        i.separation * km_per_unit(),
        c[0][0],
        c[0][1],
        c[0][2],
        c[1][0],
        c[1][1],
        c[1][2],
        i.omega,
        i.baryon_masses[0],
        i.baryon_masses[1],
        f.isolated_adm[0],
        f.isolated_adm[1],
        f.isolated_adm[0] + f.isolated_adm[1],
        i.adm_mass,
        f.chi[0],
        f.chi[1],
        d.len(),
        if f.eos_check.is_empty() { String::new() } else { format!("; {}", f.eos_check) }
    )
}

/// The run file's kind.
pub const KIND: &str = "fuka";

/// The keys of `[initial_data] kind = "fuka"` (the registry's entry, [`crate::run::registry::builtin`]): LORENE's, the
/// Γ-law's `gamma` and the tolerance of the EOS comparison. The evolution's EOS otherwise comes from `[fluid]`, the
/// atmosphere's density from `[fluid.atmosphere] rho_atm` and the initial gauge from `[gauge] initial` (format 3; the
/// parser puts them into the kept table under their format-2 names, `rho_atm` and `initial_gauge`, as given).
pub const KEYS: &[crate::run::registry::KeySpec] = {
    use crate::run::registry::keys::{need, When};
    use crate::run::registry::{table::STAR_CENTRE, KeySpec, KeyType::*};
    &[
        KeySpec::new("file", Text).doc("the values of fuka-export (at the points of roemer fuka-points)").required(),
        KeySpec::new("star_centre", Tables).doc("the two stars' centres, as fuka-export --centres prints them").keys(STAR_CENTRE),
        KeySpec::new("gamma", Number)
            .doc("Γ of a single polytrope, evolved as a Γ-law gas; needed without [fluid] eos")
            .above(1.0)
            .below(3.0)
            .needs(&[need(When::Is("fluid.eos", &["polytrope"]), "describes the single polytrope: leave it out with [fluid] eos or [fluid.eos]")]),
        KeySpec::new("eos_tolerance", Number).doc("the largest relative difference of FUKA's pressure from the evolution's").or(0.01).above(0.0).below(1.0),
    ]
};

/// `kind = "fuka"` as the registry's initial data ([`crate::run::registry::InitialData`]): the parsed keys
/// ([`crate::run::runfile::LoreneSpec`] with its FUKA part). Its positions are the stars' centres, so that chains of
/// boxes are laid out about them and follow them; the boxes themselves are filled by the fluid systems on LORENE's
/// import path ([`crate::run::runfile::InitialDataSpec::imported`]).
#[derive(Clone, Debug)]
pub struct FukaImport(pub crate::run::runfile::LoreneSpec);

impl FukaImport {
    /// From the `[initial_data]` table (without `kind`; `[fluid] eos` and `gamma_th` copied in by the parser).
    pub fn from_table(t: &toml::Table) -> Result<Self, String> {
        crate::run::runfile::imported_spec(t, KIND).map(Self)
    }
}

impl crate::run::registry::InitialData for FukaImport {
    /// The data set read and checked against the evolution's EOS (as `roemer check` reports it).
    fn describe(&self) -> String {
        let spec = &self.0;
        let gauge = if spec.gauge_from_data { "lapse and shift from the data set" } else { "standard initial gauge ([gauge] initial, zero shift)" };
        match LoreneData::load(spec) {
            Ok((d, _)) => format!("{}; ρ_max = {:.4e}, atmosphere {:e}; {gauge}", d.describe(), d.rho_max(), spec.rho_atm),
            Err(e) => format!("imported from FUKA ({e})"),
        }
    }
    fn positions(&self) -> Vec<[f64; 3]> {
        self.0.star_centres.clone()
    }
    fn fill_tree(&self, _r: &mut crate::mesh::refinement_tree::RefinedTree, _cx: &crate::run::registry::FillCx) -> crate::Result<()> {
        Err("FUKA's data are a fluid's: the fluid systems set them up (as LORENE's), not a vacuum tree".into())
    }
    fn as_any(&self) -> Option<&dyn std::any::Any> {
        Some(self)
    }
}

#[cfg(test)]
mod tests;
