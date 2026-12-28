//! Binary-neutron-star initial data imported from LORENE: `[initial_data] kind = "lorene"`.
//!
//! LORENE (Gourgoulhon et al., <https://lorene.obspm.fr>) keeps its solutions as spectral coefficients on its
//! own multi-domain grids; its `Bin_NS` export class evaluates them at any Cartesian points. The software does
//! not link LORENE. The import runs in three steps:
//!
//! 1. `roemer lorene-points FILE.toml` writes every grid point of the run's initial boxes ([`write_points`]);
//! 2. the small C++ program `tools/lorene-export` (built against LORENE) evaluates the data set at those points
//!    and writes the values, in LORENE's units, with the physical constants LORENE used;
//! 3. the run reads them ([`LoreneData::read`]), converts them to G = c = M_sun = 1 ([`units`]) and sets up the
//!    Z4c variables (through [`crate::spacetime::z4c_grid::Z4cGrid::fill_from_adm`]: χ, γ̃_ij, K̂, Ã_ij, Γ̃^i, Θ = 0) and
//!    the fluid's primitives (ρ, v^i, p).
//!
//! The values are taken at the grid points themselves (no interpolation): LORENE's spectral evaluation is
//! exact to its own accuracy, and interpolating from a uniform grid would smear the stars' surfaces, where the
//! density's derivative jumps. The price: a new grid needs a new evaluation (a few minutes).
//!
//! Conventions (as the Einstein Toolkit's `Meudon_Bin_NS` thorn): LORENE's shift is minus the usual one
//! (β^i = −N^i); the 3-metric is dimensionless; K_ij is in c/km; the baryon density in kg/m³; the specific
//! internal energy in c²; the fluid's velocity U^i relative to the Eulerian observer in c (this is the Valencia
//! v^i); the polytrope is p = κ n^Γ in units of ρ_nuc c² / n_nuc^Γ.

use crate::hydro::fluid3d::Prim5;
use crate::initial_data::punctures::InitialLapse;
use std::collections::HashMap;
use std::path::Path;

/// The physical constants LORENE uses (its `unites.h`) and the conversions of its outputs to G = c = M_sun = 1.
/// They differ slightly from CODATA (G = 6.6726e-11, M_sun = 1.989e30 kg); importing codes use LORENE's own, so
/// that the masses and lengths of a data set come out as LORENE states them.
pub mod units {
    /// Newton's constant [m³ kg⁻¹ s⁻²].
    pub const G_SI: f64 = 6.6726e-11;
    /// The speed of light [m/s].
    pub const C_SI: f64 = 2.99792458e8;
    /// The solar mass [kg].
    pub const MSOL_SI: f64 = 1.989e30;
    /// LORENE's nuclear density, the unit of its polytropic constant [kg/m³].
    pub const RHONUC_SI: f64 = 1.66e17;

    /// The software's unit of length, G M_sun / c², in metres (≈ 1476.7 m).
    pub fn length_m() -> f64 {
        G_SI * MSOL_SI / (C_SI * C_SI)
    }

    /// The unit of length in km (LORENE's coordinates are in km).
    pub fn length_km() -> f64 {
        length_m() / 1e3
    }

    /// The unit of time, G M_sun / c³, in seconds.
    pub fn time_s() -> f64 {
        length_m() / C_SI
    }

    /// The unit of mass density, M_sun / (G M_sun / c²)³, in kg/m³ (≈ 6.18e20).
    pub fn density_si() -> f64 {
        MSOL_SI / length_m().powi(3)
    }

    /// The polytropic constant K of p = K ρ^Γ (ρ the rest-mass density) in G = c = M_sun = 1, from LORENE's κ
    /// (p = κ n^Γ in units ρ_nuc c² / n_nuc^Γ): K = κ ρ_nuc^(1−Γ) with ρ_nuc in the software's units.
    pub fn kappa_to_k(kappa: f64, gamma: f64) -> f64 {
        kappa * (RHONUC_SI / density_si()).powf(1.0 - gamma)
    }
}

/// `kind = "lorene"`: a binary neutron star imported from LORENE; also the parsed form of
/// `kind = "fuka"` ([`crate::initial_data::fuka`]: the same three steps with FUKA's exporter, `fuka` set), which the run file keeps
/// as the registry's [`Other`](crate::run::runfile::InitialDataSpec::Other) and [`imported`](crate::run::runfile::InitialDataSpec::imported) reads.
#[derive(Clone, Debug, PartialEq)]
#[non_exhaustive]
pub struct LoreneSpec {
    /// The values file of `lorene-export` (or `fuka-export`).
    pub file: String,
    pub rho_atm: f64,
    /// The initial lapse and shift: from the data set (true, `[gauge] initial = "from_data"`), or `[gauge] initial` one
    /// or pre-collapsed and zero shift (false).
    pub gauge_from_data: bool,
    /// The stars' centres (`[[initial_data.star_centre]] position`), needed before the values are evaluated by
    /// boxes that follow the stars and by the `track` observer; empty when not given.
    pub star_centres: Vec<[f64; 3]>,
    /// `kind = "fuka"`: the evolution's equation of state and how closely the data must agree with it; None for
    /// LORENE (whose polytrope comes from the data set).
    pub fuka: Option<crate::initial_data::fuka::FukaSpec>,
}

impl LoreneSpec {
    /// The run file's kind: "lorene" or "fuka".
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn kind(&self) -> &'static str {
        if self.fuka.is_some() { crate::initial_data::fuka::KIND } else { "lorene" }
    }

    /// The command that prints the stars' centres, for messages.
    #[cfg_attr(not(feature = "internals"), doc(hidden))]
    pub fn centres_command(&self) -> &'static str {
        if self.fuka.is_some() { "fuka-export --centres ID.info" } else { "lorene-export --centres RESU.d" }
    }
}

/// The scalars of a data set, in G = c = M_sun = 1 (as stated by LORENE for the whole configuration).
#[derive(Clone, Debug, PartialEq)]
pub struct LoreneInfo {
    /// The equations of state of the two stars as LORENE names them.
    pub eos_names: [String; 2],
    /// The adiabatic index Γ of both stars' polytrope.
    pub gamma: f64,
    /// The polytropic constant K of p = K ρ^Γ.
    pub k: f64,
    /// The orbital angular velocity.
    pub omega: f64,
    /// Distance between the stars' centres (density maxima), and between their barycentres.
    pub separation: f64,
    pub separation_barycentres: f64,
    /// The stars' baryon (rest) masses.
    pub baryon_masses: [f64; 2],
    /// The configuration's ADM mass and total angular momentum.
    pub adm_mass: f64,
    pub angular_momentum: f64,
    /// Coordinate radii of each star: towards the companion, along y, along z, away from the companion.
    pub radii: [[f64; 4]; 2],
    /// The stars' centres (LORENE's centres of the stars' mappings, where their densities peak), when the values
    /// file states them (lorene-export since the boxes can follow the stars: format `NRLVAL02`).
    pub centres: Option<[[f64; 3]; 2]>,
    /// The LORENE file that was evaluated.
    pub data_file: String,
    /// Data imported from FUKA (`kind = "fuka"`, [`crate::initial_data::fuka`]): what FUKA states besides; None for LORENE's.
    pub fuka: Option<crate::initial_data::fuka::FukaInfo>,
}

/// One point's data, converted: γ_ij, K_ij (xx, xy, xz, yy, yz, zz), the lapse and shift, the rest-mass density,
/// the specific internal energy, the Eulerian velocity v^i, the pressure the fluid starts with (LORENE: (Γ − 1)ρε
/// of its polytrope; FUKA: the evolution EOS's cold pressure at ρ once [`LoreneData::load`] has checked the data
/// against it) and Y_e (FUKA with a stellarcollapse table through GRHayL; NaN otherwise).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ImportedPoint {
    pub g: [f64; 6],
    pub k: [f64; 6],
    pub alpha: f64,
    pub beta: [f64; 3],
    pub rho: f64,
    pub eps: f64,
    pub v: [f64; 3],
    pub p: f64,
    pub ye: f64,
}

/// The evaluated data set at the points of `roemer lorene-points`, converted to the software's units.
pub struct LoreneData {
    pub info: LoreneInfo,
    pub(crate) samples: Vec<ImportedPoint>,
    index: HashMap<[i64; 3], usize>,
}

impl std::fmt::Debug for LoreneData {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("LoreneData").field("info", &self.info).field("points", &self.samples.len()).finish()
    }
}

const POINTS_MAGIC: &[u8; 8] = b"NRLPTS01";
const VALUES_MAGIC: &[u8; 8] = b"NRLVAL02";
/// The values files before the stars' centres were in the header (still read).
const VALUES_MAGIC_01: &[u8; 8] = b"NRLVAL01";
/// The arrays of a values file, in order.
const N_ARRAYS: usize = 24;

/// A point's key in the lookup: its coordinates in units of 1e-6 (grid points lie far further apart).
pub(crate) fn key(x: [f64; 3]) -> [i64; 3] {
    x.map(|c| (c * 1e6).round() as i64)
}

/// The grid points of every box of `rf`'s initial layout, global coordinates, each once; for a run whose fluid
/// lives on the cells of refined boxes ([`crate::run::runner::refined_fluid_run`]: `[grid] levels > 1`) also the
/// centres of every box's cells (ghost cells included), where the fluid's primitives are taken
/// ([`crate::hydro::fluid_cells::CellFluid::new`]). One-level runs: the points only, as before.
///
/// Boxes that follow the stars (`[grid.chains]`, `[grid.follow]`) are laid out about the centres of the run file's
/// `[[initial_data.star_centre]]` entries, as `kind = "stars"` lays them out about its stars.
pub fn points_of(rf: &crate::run::runfile::RunFile) -> Result<Vec<[f64; 3]>, String> {
    if crate::run::runner::refined_fluid_run(rf) {
        crate::run::runner::check_refined_stars(rf)?;
    }
    let r = crate::run::runner::layout(rf)?;
    let mut seen = std::collections::HashSet::new();
    let mut pts = Vec::new();
    for node in r.levels.iter().flatten() {
        let n = node.grid.n();
        let o = node.origin;
        for ix in 0..n {
            for iy in 0..n {
                for iz in 0..n {
                    let p = node.grid.point(ix, iy, iz);
                    let x = [p[0] + o[0], p[1] + o[1], p[2] + o[2]];
                    if seen.insert(key(x)) {
                        pts.push(x);
                    }
                }
            }
        }
    }
    if crate::run::runner::refined_fluid_run(rf) {
        for node in r.levels.iter().flatten() {
            for x in cell_centres(node.grid.n() - 1, node.grid.h(), node.origin) {
                if seen.insert(key(x)) {
                    pts.push(x);
                }
            }
        }
    }
    Ok(pts)
}

/// The centres of the `nc`³ cells of spacing `h` of a box centred on `origin`, in the order and with the
/// arithmetic of [`crate::hydro::fluid_cells::CellFluid::centre_of`].
pub fn cell_centres(nc: usize, h: f64, origin: [f64; 3]) -> impl Iterator<Item = [f64; 3]> {
    (0..nc * nc * nc).map(move |p| {
        let c = [p / (nc * nc), (p / nc) % nc, p % nc];
        std::array::from_fn(|a| origin[a] + (c[a] as f64 + 0.5 - 0.5 * nc as f64) * h)
    })
}

/// Write `points` (the software's units) for `lorene-export`: in km, with the unit used (LORENE's constants).
pub fn write_points(path: &Path, points: &[[f64; 3]]) -> Result<(), String> {
    write_points_in(path, points, units::length_km())
}

/// Write `points` in km with `km` km to the software's unit of length (`fuka-export` takes the IAU's G M_sun of
/// [`crate::hydro::eos`], the tables' units: [`crate::initial_data::fuka::km_per_unit`]).
pub fn write_points_in(path: &Path, points: &[[f64; 3]], km: f64) -> Result<(), String> {
    let mut b = Vec::with_capacity(24 + 24 * points.len());
    b.extend_from_slice(POINTS_MAGIC);
    b.extend_from_slice(&km.to_le_bytes());
    b.extend_from_slice(&(points.len() as u64).to_le_bytes());
    for p in points {
        for c in p {
            b.extend_from_slice(&(c * km).to_le_bytes());
        }
    }
    std::fs::write(path, b).map_err(|e| format!("{}: {e}", path.display()))
}

/// What `lorene-export` writes, in LORENE's units: for tests, a synthetic data set in the same format.
pub struct RawValues {
    /// G, c, M_sun, ρ_nuc as LORENE used them.
    pub constants: [f64; 4],
    /// gamma_poly1, kappa_poly1, gamma_poly2, kappa_poly2, omega [rad/s], dist, dist_mass [km], mass1_b,
    /// mass2_b, mass_adm [M_sun], angu_mom [G M_sun²/c], rad1_x_comp, rad1_y, rad1_z, rad1_x_opp, rad2_x_comp,
    /// rad2_y, rad2_z, rad2_x_opp [km].
    pub scalars: [f64; 19],
    /// The centres x, y, z of star 1 and of star 2 [km]; None in files of format `NRLVAL01`.
    pub centres: Option<[f64; 6]>,
    pub eos_names: [String; 2],
    pub data_file: String,
    /// The 24 arrays: x, y, z [km], N, β^x, β^y, β^z (LORENE's sign), g_ij, K_ij [c/km], nbar [kg/m³],
    /// ener_spec, U^i.
    pub arrays: Vec<Vec<f64>>,
}

impl RawValues {
    /// A synthetic data set, for tests and checks without LORENE: what `lorene-export` would write at the points
    /// of the file `points` (of [`write_points`], read as lorene-export reads it) for a TOV star `tov` (a single
    /// polytrope) at the origin, in LORENE's units and conventions (km, c/km, kg/m³, the shift's opposite sign, κ),
    /// with a made-up shift β = (0.01y, −0.02x, 0.003), extrinsic curvature K_ij = (1, …, 6) × 10⁻³ (1 + 0.01x) and
    /// velocity (0.1, −0.05, 0) inside the star, so that every conversion is exercised. The header: one star at the
    /// centre (zero separation, the isotropic radius in every direction, both centres at the origin), half the
    /// rest mass for each of the two.
    pub fn synthetic_tov(points: &Path, tov: &crate::hydro::fluid3d::Tov) -> Result<Self, String> {
        let (km, n, xyz) = read_points(points)?;
        // LORENE's polytropic constant: κ = K ρ_nuc^(Γ−1)
        let rho_nuc = units::RHONUC_SI / units::density_si();
        let kappa = tov.k * rho_nuc.powf(tov.gamma - 1.0);
        let mut arrays: Vec<Vec<f64>> = (0..N_ARRAYS).map(|_| Vec::with_capacity(n)).collect();
        for p in 0..n {
            let xk = [xyz[3 * p], xyz[3 * p + 1], xyz[3 * p + 2]];
            let x = xk.map(|v| v / km);
            let ((g, _k, alpha, _), q) = tov.at(x);
            let beta = [0.01 * x[1], -0.02 * x[0], 0.003];
            let kij = [1e-3, 2e-3, 3e-3, 4e-3, 5e-3, 6e-3].map(|v| v * (1.0 + 0.01 * x[0]));
            let v = if q[0] > 0.0 { [0.1, -0.05, 0.0] } else { [0.0; 3] };
            let eps = if q[0] > 0.0 { q[4] / ((tov.gamma - 1.0) * q[0]) } else { 0.0 };
            let row: Vec<f64> = xk
                .iter()
                .copied()
                .chain([alpha])
                .chain(beta.map(|b| -b))
                .chain(g)
                .chain(kij.map(|k| k / km))
                .chain([q[0] * units::density_si(), eps])
                .chain(v)
                .collect();
            for (a, val) in arrays.iter_mut().zip(row) {
                a.push(val);
            }
        }
        let r = tov.radius_isotropic * km;
        Ok(RawValues {
            constants: [units::G_SI, units::C_SI, units::MSOL_SI, units::RHONUC_SI],
            scalars: [tov.gamma, kappa, tov.gamma, kappa, 1000.0, 0.0, 0.0, 0.5 * tov.rest_mass, 0.5 * tov.rest_mass, tov.mass, 0.0, r, r, r, r, r, r, r, r],
            centres: Some([0.0; 6]),
            eos_names: ["Polytropic EOS".into(), "Polytropic EOS".into()],
            data_file: "synthetic-tov".into(),
            arrays,
        })
    }
}

impl RawValues {
    /// A synthetic binary in lorene-export's format, for tests of boxes that follow imported stars: what
    /// lorene-export would write at the points of the file `points` for two TOV stars of one polytrope, each at its
    /// position and moving with its velocity ([`crate::hydro::fluid_tree::stars::superposed`]: boosted and superposed, as
    /// `kind = "stars"` sets them up), in LORENE's units and conventions. The header: the stars' separation,
    /// isotropic radii, rest masses and centres (format `NRLVAL02`), Ω = 0, J = 0, the ADM mass the sum of the
    /// stars' masses.
    pub fn synthetic_binary(points: &Path, stars: &[crate::hydro::fluid_tree::stars::MovingStar]) -> Result<Self, String> {
        if stars.len() != 2 || stars[0].tov.k != stars[1].tov.k || stars[0].tov.gamma != stars[1].tov.gamma {
            return Err("a synthetic binary: two TOV stars of one polytrope".into());
        }
        let (km, n, xyz) = read_points(points)?;
        let (gamma, k) = (stars[0].tov.gamma, stars[0].tov.k);
        let kappa = k * (units::RHONUC_SI / units::density_si()).powf(gamma - 1.0);
        let mut arrays: Vec<Vec<f64>> = (0..N_ARRAYS).map(|_| Vec::with_capacity(n)).collect();
        for p in 0..n {
            let xk = [xyz[3 * p], xyz[3 * p + 1], xyz[3 * p + 2]];
            let ((g, kij, alpha, beta), q) = crate::hydro::fluid_tree::stars::superposed(stars, xk.map(|v| v / km));
            let eps = if q[0] > 0.0 { q[4] / ((gamma - 1.0) * q[0]) } else { 0.0 };
            let row: Vec<f64> = xk
                .iter()
                .copied()
                .chain([alpha])
                .chain(beta.map(|b| -b))
                .chain(g)
                .chain(kij.map(|k| k / km))
                .chain([q[0] * units::density_si(), eps])
                .chain([q[1], q[2], q[3]])
                .collect();
            for (a, val) in arrays.iter_mut().zip(row) {
                a.push(val);
            }
        }
        let (a, b) = (stars[0].position, stars[1].position);
        let d = (0..3).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>().sqrt() * km;
        let (r1, r2) = (stars[0].tov.radius_isotropic * km, stars[1].tov.radius_isotropic * km);
        Ok(RawValues {
            constants: [units::G_SI, units::C_SI, units::MSOL_SI, units::RHONUC_SI],
            scalars: [gamma, kappa, gamma, kappa, 0.0, d, d, stars[0].tov.rest_mass, stars[1].tov.rest_mass, stars[0].tov.mass + stars[1].tov.mass, 0.0, r1, r1, r1, r1, r2, r2, r2, r2],
            centres: Some([a[0] * km, a[1] * km, a[2] * km, b[0] * km, b[1] * km, b[2] * km]),
            eos_names: ["Polytropic EOS".into(), "Polytropic EOS".into()],
            data_file: "synthetic-binary".into(),
            arrays,
        })
    }
}

/// A points file of [`write_points`], read as lorene-export reads it: the unit of length in km, the number of
/// points, the coordinates in km.
pub(crate) fn read_points(points: &Path) -> Result<(f64, usize, Vec<f64>), String> {
    let bytes = std::fs::read(points).map_err(|e| format!("{}: {e}", points.display()))?;
    if bytes.len() < 24 || &bytes[..8] != POINTS_MAGIC {
        return Err(format!("{}: not a points file of roemer lorene-points", points.display()));
    }
    let km = f64::from_le_bytes(bytes[8..16].try_into().unwrap());
    let n = u64::from_le_bytes(bytes[16..24].try_into().unwrap()) as usize;
    let xyz: Vec<f64> = bytes[24..].chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect();
    if xyz.len() != 3 * n {
        return Err(format!("{}: {} coordinates for {n} points", points.display(), xyz.len()));
    }
    Ok((km, n, xyz))
}

/// Little-endian reads from a byte slice.
pub(crate) struct Cursor<'a> {
    pub(crate) bytes: &'a [u8],
    pub(crate) at: usize,
}

impl<'a> Cursor<'a> {
    pub(crate) fn take(&mut self, k: usize) -> Option<&'a [u8]> {
        let s = self.bytes.get(self.at..self.at.checked_add(k)?)?;
        self.at += k;
        Some(s)
    }

    pub(crate) fn u64(&mut self) -> Option<u64> {
        Some(u64::from_le_bytes(self.take(8)?.try_into().ok()?))
    }

    pub(crate) fn f64(&mut self) -> Option<f64> {
        Some(f64::from_le_bytes(self.take(8)?.try_into().ok()?))
    }
}

impl RawValues {
    /// Write in `lorene-export`'s format.
    pub fn write(&self, path: &Path) -> Result<(), String> {
        let n = self.arrays[0].len();
        let mut b = Vec::new();
        b.extend_from_slice(if self.centres.is_some() { VALUES_MAGIC } else { VALUES_MAGIC_01 });
        b.extend_from_slice(&(n as u64).to_le_bytes());
        for v in self.constants.iter().chain(&self.scalars).chain(self.centres.iter().flatten()) {
            b.extend_from_slice(&v.to_le_bytes());
        }
        for name in &self.eos_names {
            let mut s = [0u8; 100];
            let bytes = name.as_bytes();
            s[..bytes.len().min(99)].copy_from_slice(&bytes[..bytes.len().min(99)]);
            b.extend_from_slice(&s);
        }
        b.extend_from_slice(&(self.data_file.len() as u64).to_le_bytes());
        b.extend_from_slice(self.data_file.as_bytes());
        for a in &self.arrays {
            assert_eq!(a.len(), n);
            for v in a {
                b.extend_from_slice(&v.to_le_bytes());
            }
        }
        std::fs::write(path, b).map_err(|e| format!("{}: {e}", path.display()))
    }

    fn read(path: &Path) -> Result<Self, String> {
        let bytes = std::fs::read(path).map_err(|e| format!("{}: {e} (make it with roemer lorene-points and lorene-export, or for FUKA data roemer fuka-points and fuka-export: see the guide)", path.display()))?;
        let bad = format!("{}: truncated or not a values file of lorene-export or fuka-export", path.display());
        let mut c = Cursor { bytes: &bytes, at: 0 };
        let magic = c.take(8).ok_or_else(|| bad.clone())?;
        if magic != VALUES_MAGIC && magic != VALUES_MAGIC_01 {
            return Err(bad);
        }
        let n = c.u64().ok_or_else(|| bad.clone())? as usize;
        let mut constants = [0.0; 4];
        for v in constants.iter_mut() {
            *v = c.f64().ok_or_else(|| bad.clone())?;
        }
        let mut scalars = [0.0; 19];
        for v in scalars.iter_mut() {
            *v = c.f64().ok_or_else(|| bad.clone())?;
        }
        let centres = if magic == VALUES_MAGIC {
            let mut x = [0.0; 6];
            for v in x.iter_mut() {
                *v = c.f64().ok_or_else(|| bad.clone())?;
            }
            Some(x)
        } else {
            None
        };
        let mut name = || -> Option<String> {
            let s = c.take(100)?;
            let end = s.iter().position(|&b| b == 0).unwrap_or(100);
            Some(String::from_utf8_lossy(&s[..end]).trim().to_string())
        };
        let eos_names = [name().ok_or_else(|| bad.clone())?, name().ok_or_else(|| bad.clone())?];
        let len = c.u64().ok_or_else(|| bad.clone())? as usize;
        let data_file = String::from_utf8_lossy(c.take(len).ok_or_else(|| bad.clone())?).to_string();
        let mut arrays = Vec::with_capacity(N_ARRAYS);
        for _ in 0..N_ARRAYS {
            let s = c.take(8 * n).ok_or_else(|| bad.clone())?;
            arrays.push(s.chunks_exact(8).map(|b| f64::from_le_bytes(b.try_into().unwrap())).collect());
        }
        if c.at != bytes.len() {
            return Err(format!("{}: {} bytes after the data", path.display(), bytes.len() - c.at));
        }
        Ok(Self { constants, scalars, centres, eos_names, data_file, arrays })
    }
}

/// Refuse imported values that no star can have, with the first point where they are: numbers that are none, a density
/// below 0, a lapse or a determinant of the metric that is not positive, a speed at or above that of light; and a set
/// without points or without matter.
fn check_values(points: &[[f64; 3]], samples: &[ImportedPoint]) -> Result<(), String> {
    for (x, s) in points.iter().zip(samples) {
        let g = &s.g;
        let v2 = g[0] * s.v[0] * s.v[0] + g[3] * s.v[1] * s.v[1] + g[5] * s.v[2] * s.v[2] + 2.0 * (g[1] * s.v[0] * s.v[1] + g[2] * s.v[0] * s.v[2] + g[4] * s.v[1] * s.v[2]);
        let numbers = [s.alpha, s.rho, s.eps, s.p].iter().chain(g).chain(&s.k).chain(&s.beta).chain(&s.v).all(|v| v.is_finite());
        let what = if !numbers {
            "non-finite values".to_string()
        } else if s.rho < 0.0 {
            format!("the density {:e} is negative", s.rho)
        } else if s.alpha <= 0.0 {
            format!("the lapse {} is not positive", s.alpha)
        } else if crate::spacetime::z4c::det(g) <= 0.0 {
            format!("the metric's determinant {} is not positive", crate::spacetime::z4c::det(g))
        } else if v2 >= 1.0 {
            format!("the fluid's speed {} is not below that of light", v2.sqrt())
        } else {
            continue;
        };
        return Err(format!("{what} at {x:?}: not the data of a star"));
    }
    match samples.iter().any(|s| s.rho > 0.0) {
        true => Ok(()),
        false => Err(format!("none of the {} points holds matter: the grid they were made for does not reach the stars, or the values are empty", samples.len())),
    }
}

impl LoreneData {
    /// Read a values file of `lorene-export` (or of `fuka-export`: [`crate::initial_data::fuka`]) and convert it to
    /// G = c = M_sun = 1.
    /// An error is a [`crate::Error::InitialData`].
    pub fn read(path: &Path) -> crate::Result<Self> {
        Self::read_s(path).map_err(crate::Error::initial_data)
    }

    fn read_s(path: &Path) -> Result<Self, String> {
        if crate::initial_data::fuka_hole::is_hole_values(path) {
            return Err(format!("{}: values of a single black hole: use kind = \"fuka_hole\"", path.display()));
        }
        if crate::initial_data::fuka::is_fuka_values(path) {
            return crate::initial_data::fuka::RawFuka::read(path)?.to_data().map_err(|e| format!("{}: {e}", path.display()));
        }
        Self::from_raw(RawValues::read(path)?).map_err(|e| format!("{}: {e}", path.display()))
    }

    /// The data of a `kind = "lorene"` or `"fuka"` run and the fluid's equation of state: LORENE's polytrope as a
    /// Γ-law gas ([`Self::eos`]); for FUKA the run file's, the data checked against it and the pressures taken
    /// from it ([`crate::initial_data::fuka::adopt_eos`]). The values file must be of the run file's kind.
    /// An error is a [`crate::Error::InitialData`].
    pub fn load(spec: &LoreneSpec) -> crate::Result<(Self, crate::hydro::eos::Eos)> {
        Self::load_s(spec).map_err(crate::Error::initial_data)
    }

    fn load_s(spec: &LoreneSpec) -> Result<(Self, crate::hydro::eos::Eos), String> {
        let mut d = Self::read(Path::new(&spec.file))?;
        match (&spec.fuka, d.info.fuka.is_some()) {
            (None, false) => {
                let eos = d.eos()?;
                Ok((d, eos))
            }
            (Some(f), true) => {
                let eos = crate::initial_data::fuka::adopt_eos(&mut d, f).map_err(|e| format!("{}: {e}", spec.file))?;
                Ok((d, eos))
            }
            (None, true) => Err(format!("{}: values of fuka-export, but kind = \"lorene\": use kind = \"fuka\"", spec.file)),
            (Some(_), false) => Err(format!("{}: values of lorene-export, but kind = \"fuka\": use kind = \"lorene\"", spec.file)),
        }
    }

    /// Data from converted samples at their points (the software's units), each point once.
    pub(crate) fn from_parts(info: LoreneInfo, points: &[[f64; 3]], samples: Vec<ImportedPoint>) -> Result<Self, String> {
        let mut index = HashMap::with_capacity(points.len());
        for (p, &x) in points.iter().enumerate() {
            if index.insert(key(x), p).is_some() {
                return Err(format!("the point {x:?} appears twice"));
            }
        }
        check_values(points, &samples)?;
        Ok(Self { info, samples, index })
    }

    /// Convert raw values (LORENE's units) to the software's.
    #[allow(clippy::needless_range_loop)] // p indexes all 24 arrays
    pub fn from_raw(raw: RawValues) -> Result<Self, String> {
        let want = [units::G_SI, units::C_SI, units::MSOL_SI, units::RHONUC_SI];
        for (i, (&got, &w)) in raw.constants.iter().zip(&want).enumerate() {
            if ((got - w) / w).abs() > 1e-12 {
                return Err(format!(
                    "LORENE's constant {} is {got:e} here but {w:e} in the software: the values were made with another LORENE version; the conversion needs updating",
                    ["G", "c", "M_sun", "rho_nuc"][i]
                ));
            }
        }
        let s = &raw.scalars;
        let (gamma1, kappa1, gamma2, kappa2) = (s[0], s[1], s[2], s[3]);
        if gamma1 <= 1.0 || kappa1 <= 0.0 || gamma1 != gamma2 || kappa1 != kappa2 {
            return Err(format!(
                "the stars' equations of state ('{}': Γ = {gamma1}, κ = {kappa1}; '{}': Γ = {gamma2}, κ = {kappa2}) are not one polytrope: only single polytropes (an ideal gas in the evolution) are imported so far",
                raw.eos_names[0], raw.eos_names[1]
            ));
        }
        let (km, t) = (units::length_km(), units::time_s());
        let info = LoreneInfo {
            eos_names: raw.eos_names.clone(),
            gamma: gamma1,
            k: units::kappa_to_k(kappa1, gamma1),
            omega: s[4] * t,
            separation: s[5] / km,
            separation_barycentres: s[6] / km,
            baryon_masses: [s[7], s[8]],
            adm_mass: s[9],
            angular_momentum: s[10],
            radii: [[s[11] / km, s[12] / km, s[13] / km, s[14] / km], [s[15] / km, s[16] / km, s[17] / km, s[18] / km]],
            centres: raw.centres.map(|c| [[c[0] / km, c[1] / km, c[2] / km], [c[3] / km, c[4] / km, c[5] / km]]),
            data_file: raw.data_file.clone(),
            fuka: None,
        };
        let a = &raw.arrays;
        let n = a[0].len();
        let rho_unit = units::density_si();
        let mut samples = Vec::with_capacity(n);
        let mut index = HashMap::with_capacity(n);
        let mut points = Vec::with_capacity(n);
        for p in 0..n {
            let x = [a[0][p] / km, a[1][p] / km, a[2][p] / km];
            points.push(x);
            if index.insert(key(x), p).is_some() {
                return Err(format!("the point {x:?} appears twice"));
            }
            samples.push(ImportedPoint {
                g: std::array::from_fn(|c| a[7 + c][p]),
                k: std::array::from_fn(|c| a[13 + c][p] * km),
                alpha: a[3][p],
                beta: [-a[4][p], -a[5][p], -a[6][p]],
                rho: a[19][p] / rho_unit,
                eps: a[20][p],
                v: [a[21][p], a[22][p], a[23][p]],
                p: (gamma1 - 1.0) * (a[19][p] / rho_unit) * a[20][p],
                ye: f64::NAN,
            });
        }
        check_values(&points, &samples)?;
        Ok(Self { info, samples, index })
    }

    /// The number of points.
    pub fn len(&self) -> usize {
        self.samples.len()
    }

    pub fn is_empty(&self) -> bool {
        self.samples.is_empty()
    }

    /// The data at grid point `x` (global coordinates), if it was evaluated.
    pub fn sample(&self, x: [f64; 3]) -> Option<&ImportedPoint> {
        self.index.get(&key(x)).map(|&p| &self.samples[p])
    }

    /// An error naming how many of `points` were not evaluated (the grid changed since `roemer lorene-points`).
    pub fn check_covers(&self, points: impl IntoIterator<Item = [f64; 3]>) -> Result<(), String> {
        let (mut missing, mut first) = (0usize, None);
        for x in points {
            if self.sample(x).is_none() {
                missing += 1;
                first.get_or_insert(x);
            }
        }
        match first {
            None => Ok(()),
            Some(x) => Err(format!(
                "the imported values do not cover this grid ({missing} points missing, e.g. {x:?}): the grid changed since they were evaluated; run roemer lorene-points (fuka-points) and lorene-export (fuka-export) again"
            )),
        }
    }

    /// The ADM data (γ_ij, K_ij, α, β^i) at grid point `x` for [`crate::spacetime::z4c_grid::Z4cGrid::fill_from_adm`]: the lapse
    /// and shift from the data set (`lapse` = None), or the standard initial gauge (α = 1 or ψ⁻² = χ^½ from
    /// `lapse`, zero shift). Panics at a point that was not evaluated: check with [`Self::check_covers`] first.
    pub fn adm(&self, lapse: Option<InitialLapse>) -> impl Fn([f64; 3]) -> ([f64; 6], [f64; 6], f64, [f64; 3]) + Sync + '_ {
        move |x| {
            let s = self.sample(x).unwrap_or_else(|| panic!("LORENE data: no value at {x:?}"));
            match lapse {
                None => (s.g, s.k, s.alpha, s.beta),
                Some(l) => {
                    let alpha = match l {
                        InitialLapse::One => 1.0,
                        // ψ⁻² = (det γ)^(−1/6)
                        InitialLapse::PreCollapsed => crate::spacetime::z4c::det(&s.g).powf(-1.0 / 6.0),
                    };
                    (s.g, s.k, alpha, [0.0; 3])
                }
            }
        }
    }

    /// The fluid's equation of state: the data set's polytrope p = K ρ^Γ, evolved as the Γ-law gas p = (Γ − 1)ρε
    /// ([`crate::hydro::eos::Eos::GammaLaw`] with the data's Γ; on the polytrope ε = K ρ^(Γ−1)/(Γ − 1), so the two agree).
    /// Refused when the values do not lie on that polytrope: the largest |(Γ − 1)ρε − Kρ^Γ| over the points above
    /// 10⁻⁴ of K ρ_max^Γ (the benchmark's is 2 × 10⁻⁶, the conversion's round-off): a data set with a thermal part
    /// or another equation of state than its header states.
    pub fn eos(&self) -> Result<crate::hydro::eos::Eos, String> {
        let m = self.polytrope_mismatch();
        if m.is_nan() || m > 1e-4 {
            return Err(format!(
                "LORENE data '{}': the pressure (Γ − 1)ρε departs from the stated polytrope (Γ = {}, K = {:.6}) by {m:.2e} of the central pressure: not a cold single polytrope",
                self.info.data_file, self.info.gamma, self.info.k
            ));
        }
        Ok(crate::hydro::eos::Eos::GammaLaw(crate::hydro::eos::GammaLaw { gamma: self.info.gamma }))
    }

    /// The fluid's primitives (ρ, v^i, p) at grid point `x`: LORENE's with p = (Γ − 1) ρ ε (the ideal gas the
    /// fluid evolves with; on the polytrope it equals K ρ^Γ); FUKA's with the evolution EOS's cold pressure
    /// ([`Self::load`]).
    pub fn primitive(&self, x: [f64; 3]) -> Prim5 {
        let s = self.sample(x).unwrap_or_else(|| panic!("imported data: no value at {x:?}"));
        [s.rho, s.v[0], s.v[1], s.v[2], s.p]
    }

    /// The largest |p − K ρ^Γ| / (K ρ_max^Γ) over the points: how well the density and the specific energy agree
    /// with the polytrope after the conversion (round-off for consistent units).
    pub fn polytrope_mismatch(&self) -> f64 {
        let (gm, k) = (self.info.gamma, self.info.k);
        let rho_max = self.samples.iter().fold(0.0f64, |m, s| m.max(s.rho));
        let scale = k * rho_max.powf(gm);
        self.samples.iter().fold(0.0f64, |m, s| m.max(((gm - 1.0) * s.rho * s.eps - k * s.rho.powf(gm)).abs() / scale))
    }

    /// The stars a run tracks (boxes that follow them, the `track` observer), at the centres `given` in the run
    /// file (`[[initial_data.star_centre]]`, in that order), checked against the data set: each must lie within
    /// `tolerance` (a cell of the finest level) of one of the data set's centres (the header's, from lorene-export;
    /// for values files without them, the largest density evaluated within the star's radius), the two of
    /// different stars. Each star's radius is its largest coordinate radius in the data set, its central density
    /// the largest evaluated within that radius.
    pub fn stars_at(&self, given: &[[f64; 3]], tolerance: f64) -> Result<Vec<crate::hydro::fluid_tree::stars::TrackedStar>, String> {
        let dist = |a: [f64; 3], b: [f64; 3]| (0..3).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>().sqrt();
        let r_max = |k: usize| self.info.radii[k].iter().fold(0.0f64, |m, &v| m.max(v));
        // the samples' positions from their keys
        let positions: Vec<[f64; 3]> = {
            let mut x = vec![[0.0; 3]; self.samples.len()];
            for (k, &p) in &self.index {
                x[p] = k.map(|v| v as f64 * 1e-6);
            }
            x
        };
        let mut used = Vec::new();
        let mut places: Vec<[f64; 3]> = Vec::new();
        let mut out = Vec::new();
        for (i, &c) in given.iter().enumerate() {
            let (k, radius) = match self.info.centres {
                Some(cs) => {
                    let k = if dist(c, cs[0]) <= dist(c, cs[1]) { 0 } else { 1 };
                    (Some(k), r_max(k))
                }
                None => (None, r_max(0).max(r_max(1))),
            };
            // the largest density within the radius
            let (mut rho_c, mut at) = (0.0f64, c);
            for (s, &x) in self.samples.iter().zip(&positions) {
                if s.rho > rho_c && dist(x, c) < radius {
                    rho_c = s.rho;
                    at = x;
                }
            }
            let (centre, what) = match (k, self.info.centres) {
                (Some(k), Some(cs)) => (cs[k], format!("the data set's centre of star {}", k + 1)),
                _ => (at, "the largest density evaluated near it".to_string()),
            };
            let d = dist(c, centre);
            if rho_c <= 0.0 || d > tolerance {
                return Err(format!(
                    "[[initial_data.star_centre]] {} at {c:?} is {d:.4} from {what}, {centre:?}: more than a cell of the finest level ({tolerance:.4}); take the centres from {}-export --centres",
                    i + 1,
                    if self.info.fuka.is_some() { "fuka" } else { "lorene" }
                ));
            }
            // (without the data set's centres two entries that lead to one density maximum are one star)
            if k.is_some_and(|k| used.contains(&k)) || (k.is_none() && places.iter().any(|&p| dist(p, centre) <= tolerance)) {
                return Err(format!("[[initial_data.star_centre]] {}: the same star as an earlier entry", i + 1));
            }
            used.extend(k);
            places.push(centre);
            out.push(crate::hydro::fluid_tree::stars::TrackedStar { position: c, radius, rho_c });
        }
        Ok(out)
    }

    /// p / ρ^Γ at the largest density: the K of a polytrope through the stars' centres (for FUKA's data, which
    /// state no K; the unused TOV star of a one-level run).
    pub fn central_k(&self, gamma: f64) -> f64 {
        let s = self.samples.iter().fold(None::<&ImportedPoint>, |m, s| if m.is_none_or(|m| s.rho > m.rho) { Some(s) } else { m });
        s.map_or(0.0, |s| s.p / s.rho.powf(gamma))
    }

    /// The largest rest-mass density.
    pub fn rho_max(&self) -> f64 {
        self.samples.iter().fold(0.0f64, |m, s| m.max(s.rho))
    }

    /// The smallest half-width of a grid centred on the origin that holds both stars (with a fifth of a star's
    /// size as margin).
    pub fn half_width_needed(&self) -> f64 {
        let i = &self.info;
        let half_sep = 0.5 * i.separation;
        let r_out = i.radii.iter().map(|r| r[3]).fold(0.0f64, f64::max);
        let r_side = i.radii.iter().map(|r| r[1].max(r[2])).fold(0.0f64, f64::max);
        (half_sep + 1.2 * r_out).max(1.2 * r_side)
    }

    /// One line for `roemer check` and the output's attributes.
    pub fn describe(&self) -> String {
        if self.info.fuka.is_some() {
            return crate::initial_data::fuka::describe(self);
        }
        let i = &self.info;
        format!(
            "LORENE binary neutron star from '{}': polytrope Γ = {}, K = {:.4} ({}), separation {:.3} ({:.2} km){}, Ω = {:.6} ({:.1} rad/s), baryon masses {} + {}, M_ADM = {}, J = {}, {} points",
            i.data_file,
            i.gamma,
            i.k,
            i.eos_names[0],
            i.separation,
            i.separation * units::length_km(),
            match i.centres {
                Some(c) => format!(", centres ({:.5}, {:.5}, {:.5}) and ({:.5}, {:.5}, {:.5})", c[0][0], c[0][1], c[0][2], c[1][0], c[1][1], c[1][2]),
                None => String::new(),
            },
            i.omega,
            i.omega / units::time_s(),
            i.baryon_masses[0],
            i.baryon_masses[1],
            i.adm_mass,
            i.angular_momentum,
            self.len()
        )
    }
}

/// The ADM mass of conformally flat data, M = −(1/2π) ∮ ∂_r ψ dS with ψ = χ^(−1/4), on a coordinate sphere of radius
/// `radius` about the grid's centre (`n_theta` Gauss–Legendre rings), ∂ψ by 4th-order differences. For
/// ψ = 1 + M/2r + (higher multipoles) it is exact at any radius, unlike the ADM surface integral of the metric
/// ([`crate::spacetime::z4c_grid::Z4cGrid::adm_mass`], whose error is O(M/R)); only the source outside the sphere (here
/// the K_ij K^ij of the orbit, falling as r⁻⁶) is missed.
pub fn adm_mass_conformally_flat(grid: &crate::spacetime::z4c_grid::Z4cGrid, radius: f64, n_theta: usize) -> f64 {
    let (n, h) = (grid.n(), grid.h());
    let psi = |ix: usize, iy: usize, iz: usize| grid.get(ix, iy, iz, crate::spacetime::z4c::Z_CHI).powf(-0.25);
    let mut d = vec![0.0; n * n * n * 3];
    for ix in 2..n - 2 {
        for iy in 2..n - 2 {
            for iz in 2..n - 2 {
                let o = ((ix * n + iy) * n + iz) * 3;
                let fd = |a: f64, b: f64, c: f64, e: f64| (a - 8.0 * b + 8.0 * c - e) / (12.0 * h);
                d[o] = fd(psi(ix - 2, iy, iz), psi(ix - 1, iy, iz), psi(ix + 1, iy, iz), psi(ix + 2, iy, iz));
                d[o + 1] = fd(psi(ix, iy - 2, iz), psi(ix, iy - 1, iz), psi(ix, iy + 1, iz), psi(ix, iy + 2, iz));
                d[o + 2] = fd(psi(ix, iy, iz - 2), psi(ix, iy, iz - 1), psi(ix, iy, iz + 1), psi(ix, iy, iz + 2));
            }
        }
    }
    let sphere = crate::analysis::sphere::SphereQuadrature::new(radius, n_theta);
    let mut flux = 0.0;
    for q in &sphere.nodes {
        let mut dr = 0.0;
        for i in 0..3 {
            dr += crate::analysis::sphere::interpolate(&d, n, h, 3, i, q.x).expect("sphere outside the grid") * q.x[i] / radius;
        }
        flux += q.weight * dr;
    }
    -flux * radius * radius / (2.0 * std::f64::consts::PI)
}

#[cfg(test)]
mod tests {
    use crate::hydro::fluid_options::FluidOptions;
    use super::*;
    use crate::hydro::fluid3d::Tov;

    /// The unit conversions against independent numbers: the length unit G M_sun/c² with LORENE's constants, and
    /// the polytropic constant of the Γ = 2 data sets: κ = 0.0332278 in LORENE's units (as G2_I14vs14_D4R33_45km
    /// states it) gives K ≈ 123.64 in G = c = M_sun = 1, the value usually quoted for these data (123.6489; the
    /// last digits depend on the constants used).
    #[test]
    fn unit_conversions() {
        assert!((units::length_km() - 1.476_7).abs() < 1e-4, "{}", units::length_km());
        // 1 M_sun of time ≈ 4.9257 µs
        assert!((units::time_s() * 1e6 - 4.9257).abs() < 1e-3, "{}", units::time_s());
        // ρ_nuc in the software's units: 1.66e17 kg/m³ × (1476.7 m)³ / 1.989e30 kg
        let rho_nuc = units::RHONUC_SI / units::density_si();
        assert!((rho_nuc - 2.6876e-4).abs() < 1e-7, "{rho_nuc}");
        // K for Γ = 2: κ / ρ_nuc
        assert!((units::kappa_to_k(0.0332, 2.0) - 0.0332 / rho_nuc).abs() < 1e-9);
        // G2_I14vs14_D4R33_45km states κ = 0.0332278
        assert!((units::kappa_to_k(0.0332278, 2.0) / 123.6489 - 1.0).abs() < 2e-4, "{}", units::kappa_to_k(0.0332278, 2.0));
        // Γ = 1 would leave κ as it is
        assert_eq!(units::kappa_to_k(0.5, 1.0), 0.5);
    }

    /// A synthetic data set in lorene-export's format: a TOV star (K = 100, Γ = 2) at the origin, written in
    /// LORENE's units and conventions (km, c/km, kg/m³, the shift's opposite sign), read back on a grid.
    fn synthetic(dir: &Path, n: usize, h: f64, tov: &Tov) -> (std::path::PathBuf, Vec<[f64; 3]>) {
        let c = (n - 1) as f64 / 2.0;
        let pts: Vec<[f64; 3]> = (0..n * n * n).map(|p| [(p / (n * n)) as f64, ((p / n) % n) as f64, (p % n) as f64].map(|i| (i - c) * h)).collect();
        // write the points as roemer lorene-points does, then read them back as lorene-export does
        let pp = dir.join("points.bin");
        write_points(&pp, &pts).unwrap();
        let bytes = std::fs::read(&pp).unwrap();
        assert_eq!(&bytes[..8], POINTS_MAGIC);
        assert_eq!(u64::from_le_bytes(bytes[16..24].try_into().unwrap()) as usize, pts.len());
        let path = dir.join("values.bin");
        RawValues::synthetic_tov(&pp, tov).unwrap().write(&path).unwrap();
        (path, pts)
    }

    /// The reader on a synthetic file: every field converted back to the software's units and conventions, the
    /// grid covered, the star's rest mass on the grid as the TOV solution's.
    #[test]
    fn reads_a_synthetic_tov_star() {
        let dir = std::env::temp_dir().join(format!("nr-lorene-test-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let tov = Tov::solve(100.0, 2.0, 1.28e-3);
        let (n, h) = (61, 0.5);
        let (path, pts) = synthetic(&dir, n, h, &tov);
        let d = LoreneData::read(&path).unwrap();
        assert_eq!(d.len(), n * n * n);
        assert!((d.info.k - 100.0).abs() < 1e-9, "K = {}", d.info.k);
        assert_eq!(d.info.gamma, 2.0);
        assert_eq!(d.info.separation, 0.0);
        assert!((d.info.radii[1][2] - tov.radius_isotropic).abs() < 1e-12);
        assert!((d.info.omega / units::time_s() - 1000.0).abs() < 1e-9);
        assert!(d.polytrope_mismatch() < 1e-12, "{}", d.polytrope_mismatch());
        d.check_covers(pts.iter().copied()).unwrap();
        assert!(d.check_covers([[0.25, 0.0, 0.0]]).is_err());
        for &x in pts.iter().step_by(97) {
            let s = d.sample(x).unwrap();
            let ((g, _, alpha, _), q) = tov.at(x);
            assert!((s.alpha - alpha).abs() < 1e-14 && (0..6).all(|c| (s.g[c] - g[c]).abs() < 1e-14));
            assert!((s.beta[0] - 0.01 * x[1]).abs() < 1e-14 && (s.beta[1] + 0.02 * x[0]).abs() < 1e-14 && (s.beta[2] - 0.003).abs() < 1e-14);
            assert!((s.k[5] - 6e-3 * (1.0 + 0.01 * x[0])).abs() < 1e-14);
            assert!((s.rho - q[0]).abs() <= 1e-12 * q[0].max(1e-20), "{} {}", s.rho, q[0]);
            let p = d.primitive(x);
            assert!((p[4] - q[4]).abs() <= 1e-10 * q[4].max(1e-30));
        }
        // on a grid: the TOV star's rest mass (1.506; Font et al. 2002) to about 1% at this resolution
        let mut grid = crate::spacetime::z4c_grid::Z4cGrid::new(n, h, crate::spacetime::z4c_grid::Z4cBoundary::Sommerfeld);
        grid.fill_from_adm(d.adm(None));
        let fluid = crate::hydro::fluid3d::Fluid3d::new(&grid, FluidOptions::new(crate::hydro::eos::GammaLaw { gamma: 2.0 }, 1e-10), |x| {
            let mut q = d.primitive(x);
            q[1..4].fill(0.0);
            q
        });
        assert!((fluid.rest_mass() / 1.506 - 1.0).abs() < 0.01, "{}", fluid.rest_mass());
        // the conformally flat ADM mass: the TOV star's gravitational mass at any radius outside the star
        for r in [11.0, 13.0] {
            let m = adm_mass_conformally_flat(&grid, r, 24);
            assert!((m / tov.mass - 1.0).abs() < 2e-3, "M({r}) = {m}, TOV {}", tov.mass);
        }
        // the standard gauge: ψ⁻² and zero shift
        let (_, _, a, b) = d.adm(Some(InitialLapse::PreCollapsed))([0.0; 3]);
        let g = d.sample([0.0; 3]).unwrap().g;
        assert!((a - g[0].powf(-0.5)).abs() < 1e-14 && b == [0.0; 3]);
        std::fs::remove_dir_all(&dir).ok();
    }

    /// The whole path through a run file: `kind = "lorene"` with a synthetic star; `roemer check`'s build and
    /// description, a short coupled evolution in which the star keeps its rest mass, and the refusal of a grid
    /// that was not evaluated.
    #[test]
    fn a_run_from_imported_data() {
        let dir = std::env::temp_dir().join(format!("nr-lorene-run-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let tov = Tov::solve(100.0, 2.0, 1.28e-3);
        let (n, h) = (45, 0.5);
        let (path, _) = synthetic(&dir, n, h, &tov);
        let text = |points: usize| {
            format!(
                "format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = {h}\npoints = {points}\n[initial_data]\nkind = \"lorene\"\nfile = \"{}\"\n[fluid.eos]\nkind = \"from_data\"\n[fluid.atmosphere]\nrho_atm = 1e-10\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n[[observe]]\nkind = \"fluid\"\nevery = 0.5\n[[observe]]\nkind = \"constraints\"\nevery = 0.5\n",
                path.display()
            )
        };
        let rf = crate::run::runfile::parse(&text(n)).unwrap();
        assert!(rf.initial_data.is_star());
        // the points roemer lorene-points writes are those evaluated
        assert_eq!(points_of(&rf).unwrap().len(), n * n * n);
        assert!(crate::run::runner::describe(&rf).contains("LORENE binary neutron star"));
        crate::run::runner::build(&rf).unwrap();
        let other = crate::run::runfile::parse(&text(n + 4)).unwrap();
        assert!(crate::run::runner::build(&other).err().unwrap().contains("do not cover this grid"));
        crate::run::runner::run(&rf, "imported", &dir, &[], |_| {}).unwrap();
        let out = crate::run::output::RunOutput::read(&dir.join("imported.h5")).unwrap();
        assert!(out.attr("star").unwrap().contains("baryon mass"));
        let rows = &out.series("fluid").unwrap().rows;
        let (m0, m1) = (rows[0][3], rows.last().unwrap()[3]);
        // the moving star's surface meets the atmosphere (whose resets add and remove a little mass)
        assert!((m1 / m0 - 1.0).abs() < 1e-3, "rest mass {m0} -> {m1}");
        assert!((rows.last().unwrap()[1] / rows[0][1] - 1.0).abs() < 0.02, "central density {:?}", rows);
        std::fs::remove_dir_all(&dir).ok();
    }

    /// A refined run from imported data (roadmaps 5g + 5f): `kind = "lorene"` with `[grid] levels = 2` (fixed boxes);
    /// `points_of` gives every box's points and, for the cell-centred fluid, every box's cell centres; the run
    /// fills the spacetime at the points and the fluid at the cell centres from the values, keeps the rest mass,
    /// and reports the masses; values without the cell centres, a grid too small, and boxes that follow are
    /// refused.
    #[test]
    fn a_refined_run_from_imported_data() {
        let dir = std::env::temp_dir().join(format!("nr-lorene-refined-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let tov = Tov::solve(100.0, 2.0, 1.28e-3);
        let values = dir.join("values.bin");
        let text = |points: usize, extra: &str| {
            format!(
                "format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = 1.0\npoints = {points}\nlevels = 2\n{extra}[initial_data]\nkind = \"lorene\"\nfile = \"{}\"\n[fluid.eos]\nkind = \"from_data\"\n[fluid.atmosphere]\nrho_atm = 1e-10\n[gauge]\neta = 2.0\n[evolution]\nt_end = 1.0\n[evolution.damping]\nkappa1 = 0.02\n[[observe]]\nkind = \"fluid\"\nevery = 0.25\n[[observe]]\nkind = \"tracers\"\nevery = 0.5\ncount = 6\n",
                values.display()
            )
        };
        let rf = crate::run::runfile::parse(&text(25, "")).unwrap();
        assert!(crate::run::runner::refined_fluid_run(&rf));
        // the points: level 0 (25³) and level 1's points between them, then the cells of both boxes (24³ each)
        let pts = points_of(&rf).unwrap();
        let r = crate::run::runner::layout(&rf).unwrap();
        let grid_points: std::collections::HashSet<[i64; 3]> = r
            .levels
            .iter()
            .flatten()
            .flat_map(|nd| {
                let n = nd.grid.n();
                (0..n * n * n).map(move |p| {
                    let x = nd.grid.point(p / (n * n), (p / n) % n, p % n);
                    key([x[0] + nd.origin[0], x[1] + nd.origin[1], x[2] + nd.origin[2]])
                })
            })
            .collect();
        // (level 0's cell centres inside level 1 are level 1's points: each written once)
        let mut all = grid_points.clone();
        for nd in r.levels.iter().flatten() {
            all.extend(cell_centres(nd.grid.n() - 1, nd.grid.h(), nd.origin).map(key));
        }
        assert_eq!(pts.len(), all.len());
        assert_eq!(pts.len(), grid_points.len() + 2 * 24 * 24 * 24 - 12 * 12 * 12);
        assert_eq!(pts.iter().take(grid_points.len()).filter(|x| grid_points.contains(&key(**x))).count(), grid_points.len());
        // values at the points only (as a one-level evaluation of these boxes would give): refused
        let pp = dir.join("points.bin");
        write_points(&pp, &pts[..grid_points.len()]).unwrap();
        RawValues::synthetic_tov(&pp, &tov).unwrap().write(&values).unwrap();
        let e = crate::run::runner::build_fluid_tree(&rf).err().unwrap();
        assert!(e.contains("cell centres"), "{e}");
        // values at every point and cell centre
        write_points(&pp, &pts).unwrap();
        RawValues::synthetic_tov(&pp, &tov).unwrap().write(&values).unwrap();
        let ft = crate::run::runner::build_fluid_tree(&rf).unwrap();
        // the cells' densities are the TOV star's at their centres
        let f1 = &ft.fluids[1][0];
        let mid = (12 * 24 + 12) * 24 + 12;
        let c = f1.centre_of(mid);
        assert!((f1.q[mid][0] / tov.at(c).1[0] - 1.0).abs() < 1e-12, "{} {}", f1.q[mid][0], tov.at(c).1[0]);
        assert!(crate::run::runner::describe(&rf).contains("LORENE binary neutron star"));
        crate::run::runner::build(&rf).unwrap();
        // refusals: a level 0 too small for the stars, boxes that follow them
        assert!(crate::run::runner::build_fluid_tree(&crate::run::runfile::parse(&text(17, "")).unwrap()).err().unwrap().contains("does not hold the two stars"));
        // (boxes that follow the stars need their centres: [[initial_data.star_centre]])
        assert!(crate::run::runfile::parse(&text(25, "[grid.follow]\nbody = 1\n")).unwrap_err().contains("star_centre"));
        let chains = crate::run::runfile::parse(&text(25, "[grid.chains]\nfirst_level = 2\npoints = 13\n")).unwrap();
        assert!(crate::run::runner::build_fluid_tree(&chains).err().unwrap().contains("star_centre"));
        assert!(points_of(&chains).unwrap_err().contains("star_centre"));
        // a coupled run to t = 1: the rest mass kept, the star intact, the tracers carried
        crate::run::runner::run(&rf, "imported", &dir, &[], |_| {}).unwrap();
        let out = crate::run::output::RunOutput::read(&dir.join("imported.h5")).unwrap();
        let star = out.attr("star").unwrap();
        assert!(star.contains("baryon mass") && star.contains("2 levels, cell-centred"), "{star}");
        let rows = &out.series("fluid").unwrap().rows;
        let (m0, m1) = (rows[0][3], rows.last().unwrap()[3]);
        println!("refined LORENE import (synthetic TOV): rest mass {m0:.6} -> {m1:.6}, rho_c {:.6e} -> {:.6e}; {star}", rows[0][1], rows.last().unwrap()[1]);
        assert!((m0 / 1.506 - 1.0).abs() < 0.02, "rest mass {m0}");
        assert!((m1 / m0 - 1.0).abs() < 1e-3, "rest mass {m0} -> {m1}");
        assert!((rows.last().unwrap()[1] / rows[0][1] - 1.0).abs() < 0.02, "central density {rows:?}");
        assert!(out.series("tracers").is_some() && out.series("tracers_0006").is_some());
        std::fs::remove_dir_all(&dir).ok();
    }

    /// Two stars of imported data with boxes that follow them (roadmaps 5g + 5f): a synthetic binary in
    /// lorene-export's format (two TOV stars, K = 100, Γ = 2, ρ_c = 1.28 × 10⁻³, at x = ∓9 moving with v_y = ±0.3,
    /// boosted and superposed), one chain of boxes per star from level 1 about the run file's
    /// `[[initial_data.star_centre]]`, coupled to Z4c, tracked, with Ψ₄'s modes. `points_of` lays the chains out
    /// about the centres and writes their points and cell centres; the centres are checked against the data's (a
    /// cell of the finest level: 0.4 off passes, 0.6 is refused); the run equals `kind = "stars"` with the same two
    /// stars (whose set-up is the same superposition, without the round trip through LORENE's units) to round-off;
    /// the stars move by more than half a coarse cell, so the boxes move a cell with them; and a run stopped with a checkpoint
    /// and resumed is computationally equivalent (identical to the last bit) to the run straight through.
    #[test]
    fn boxes_follow_imported_stars() {
        use crate::hydro::fluid_tree::stars::MovingStar;
        let dir = std::env::temp_dir().join(format!("nr-lorene-follow-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let values = dir.join("values.bin");
        let tov = Tov::solve(100.0, 2.0, 1.28e-3);
        let stars = [MovingStar { tov: Tov::solve(100.0, 2.0, 1.28e-3), position: [-9.0, 0.0, 0.0], velocity: [0.0, 0.3, 0.0] }, MovingStar { tov: Tov::solve(100.0, 2.0, 1.28e-3), position: [9.0, 0.0, 0.0], velocity: [0.0, -0.3, 0.0] }];
        let grid = "format = 4\ndefaults = \"0.16\"\nsystem = \"fluid\"\n[grid]\nspacing = 1.0\npoints = 41\nlevels = 2\n[grid.chains]\nfirst_level = 2\npoints = 21\n[fluid.atmosphere]\nrho_atm = 1e-10\n[gauge]\neta = 2.0\n[evolution.damping]\nkappa1 = 0.02\n";
        let rest = "[evolution]\nt_end = 4.0\n[[observe]]\nkind = \"fluid\"\nevery = 0.5\n[[observe]]\nkind = \"track\"\nevery = 0.5\n[[observe]]\nkind = \"waves\"\nevery = 1.0\nradii = [14.0]\nl_max = 2\n";
        let lorene = |c1: f64| {
            format!(
                "{grid}[initial_data]\nkind = \"lorene\"\nfile = \"{}\"\n[[initial_data.star_centre]]\nposition = [{c1}, 0.0, 0.0]\n[[initial_data.star_centre]]\nposition = [9.0, 0.0, 0.0]\n[fluid.eos]\nkind = \"from_data\"\n{rest}",
                values.display()
            )
        };
        let rf = crate::run::runfile::parse(&lorene(-9.0)).unwrap();
        // the chains about the centres: level 0 (41³), then one box per star (21³), and their cells
        let pts = points_of(&rf).unwrap();
        let r = crate::run::runner::layout(&rf).unwrap();
        assert_eq!(r.levels[1].iter().map(|nd| nd.origin).collect::<Vec<_>>(), [[-9.0, 0.0, 0.0], [9.0, 0.0, 0.0]]);
        let pp = dir.join("points.bin");
        write_points(&pp, &pts).unwrap();
        RawValues::synthetic_binary(&pp, &stars).unwrap().write(&values).unwrap();
        let d = LoreneData::read(&values).unwrap();
        assert!(d.describe().contains("centres (-9.00000, 0.00000, 0.00000) and (9.00000, 0.00000, 0.00000)"), "{}", d.describe());
        // the run file's centres against the data's: within a cell of the finest level (0.5)
        let ok = d.stars_at(&[[-9.4, 0.0, 0.0], [9.0, 0.0, 0.0]], 0.5).unwrap();
        assert!((ok[0].radius - tov.radius_isotropic).abs() < 1e-12 && (ok[1].rho_c / 1.28e-3 - 1.0).abs() < 1e-12, "{ok:?}");
        let far = crate::run::runfile::parse(&lorene(-9.6)).unwrap();
        let e = crate::run::runner::build_fluid_tree(&far).err().unwrap();
        assert!(e.contains("more than a cell"), "{e}");
        assert!(d.stars_at(&[[9.0, 0.0, 0.0], [9.2, 0.0, 0.0]], 0.5).unwrap_err().contains("same star"));
        // (files without the centres: the density's maxima, which must be two)
        let mut old = RawValues::synthetic_binary(&pp, &stars).unwrap();
        old.centres = None;
        let old = LoreneData::from_raw(old).unwrap();
        assert_eq!(old.stars_at(&[[-9.0, 0.0, 0.0], [9.0, 0.0, 0.0]], 0.5).unwrap().len(), 2);
        assert!(old.stars_at(&[[9.0, 0.0, 0.0], [9.2, 0.0, 0.0]], 0.5).unwrap_err().contains("same star"));
        // the same stars as kind = "stars"
        let st = format!(
            "{grid}[initial_data]\nkind = \"stars\"\n[[initial_data.star]]\nk = 100.0\nrho_c = 1.28e-3\nposition = [-9.0, 0.0, 0.0]\nvelocity = [0.0, 0.3, 0.0]\n[[initial_data.star]]\nk = 100.0\nrho_c = 1.28e-3\nposition = [9.0, 0.0, 0.0]\nvelocity = [0.0, -0.3, 0.0]\n[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n{rest}"
        );
        let (a, b, c) = (dir.join("imported"), dir.join("stars"), dir.join("resumed"));
        crate::run::runner::run(&rf, "bns", &a, &[], |_| {}).unwrap();
        crate::run::runner::run(&crate::run::runfile::parse(&st).unwrap(), "bns", &b, &[], |_| {}).unwrap();
        let opts = crate::run::runner::RunOptions { checkpoint_minutes: Some(1e9), stop_after_steps: Some(5), ..Default::default() };
        crate::run::runner::run_with(&rf, "bns", &c, &[], &opts, |_| {}).unwrap();
        assert!(c.join("checkpoints/bns.ckpt").exists());
        crate::run::runner::run(&rf, "bns", &c, &[], |_| {}).unwrap();
        let read = |p: &Path| crate::run::output::RunOutput::read(&p.join("bns.h5")).unwrap();
        let (oa, ob, oc) = (read(&a), read(&b), read(&c));
        let mut worst = 0.0f64;
        for name in ["fluid", "track", "waves"] {
            let (sa, sb, sc) = (oa.series(name).unwrap(), ob.series(name).unwrap(), oc.series(name).unwrap());
            assert_eq!(sa.columns, sb.columns);
            assert_eq!(sa.rows.len(), sb.rows.len());
            for (ra, rc) in sa.rows.iter().zip(&sc.rows) {
                assert!(ra.iter().zip(rc).all(|(x, y)| x.to_bits() == y.to_bits()), "{name}, resumed: {ra:?} vs {rc:?}");
            }
            // the waves' modes are small (round-off of the superposition's constraints): compared on their scale
            let scale = sa.rows.iter().flatten().skip(1).fold(0.0f64, |m, v| m.max(v.abs())).max(1e-300);
            for (ra, rb) in sa.rows.iter().zip(&sb.rows) {
                for (x, y) in ra.iter().zip(rb) {
                    worst = worst.max(if name == "waves" { (x - y).abs() / scale } else { (x - y).abs() / y.abs().max(1e-3) });
                }
            }
        }
        let tr = oa.series("track").unwrap();
        assert_eq!(tr.columns, ["t", "x1", "y1", "z1", "x2", "y2", "z2"]);
        let last = tr.rows.last().unwrap();
        let fl = oa.series("fluid").unwrap();
        let (m0, m1) = (fl.rows[0][3], fl.rows.last().unwrap()[3]);
        println!("imported binary, chains following: tracked at t = 4: {last:?}; rest mass {m0:.6} -> {m1:.6}; largest difference from kind = \"stars\" {worst:.2e}; resumed bit for bit");
        assert!(worst < 1e-9, "imported and kind = \"stars\" differ by {worst:e}");
        // each star moved by more than half a coarse cell along y (so its chain moved a cell with it: boxes move
        // by whole parent cells, the nearest to the centre), not along x
        assert!(last[2] > 0.6 && last[5] < -0.6 && (last[1] + 9.0).abs() < 0.2 && (last[4] - 9.0).abs() < 0.2, "{last:?}");
        assert!((m1 / m0 - 1.0).abs() < 1e-3, "rest mass {m0} -> {m1}");
        // a resume after the data set changed at the same path is refused, naming the file (review 1.14: the
        // checkpoint records each input file's size and SHA-256)
        let d2 = dir.join("changed");
        crate::run::runner::run_with(&rf, "bns", &d2, &[], &opts, |_| {}).unwrap();
        let moved = [MovingStar { tov: Tov::solve(100.0, 2.0, 1.28e-3), position: [-9.0, 0.0, 0.0], velocity: [0.0, 0.31, 0.0] }, MovingStar { tov: Tov::solve(100.0, 2.0, 1.28e-3), position: [9.0, 0.0, 0.0], velocity: [0.0, -0.3, 0.0] }];
        RawValues::synthetic_binary(&pp, &moved).unwrap().write(&values).unwrap();
        let e = crate::run::runner::run(&rf, "bns", &d2, &[], |_| {}).unwrap_err();
        assert!(e.contains("holds something else") && e.contains(&values.display().to_string()), "{e}");
        std::fs::remove_dir_all(&dir).ok();
    }

    /// The equation of state comes from the data set (roadmap 5e's `Eos`): the Γ-law with the data's Γ, its K
    /// checked against the values; values off the stated polytrope (here ε 1% too large: a thermal part) are refused.
    #[test]
    fn the_equation_of_state_is_the_data_sets_polytrope() {
        let dir = std::env::temp_dir().join(format!("nr-lorene-eos-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let tov = Tov::solve(100.0, 2.0, 1.28e-3);
        let (path, _) = synthetic(&dir, 21, 1.0, &tov);
        let d = LoreneData::read(&path).unwrap();
        assert_eq!(d.eos().unwrap(), crate::hydro::eos::Eos::GammaLaw(crate::hydro::eos::GammaLaw { gamma: 2.0 }));
        let pp = dir.join("points.bin");
        let mut raw = RawValues::synthetic_tov(&pp, &tov).unwrap();
        for e in raw.arrays[20].iter_mut() {
            *e *= 1.01;
        }
        let e = LoreneData::from_raw(raw).unwrap().eos().unwrap_err();
        assert!(e.contains("departs from the stated polytrope"), "{e}");
        std::fs::remove_dir_all(&dir).ok();
    }

    /// Values that no star can have are refused with their place: they went through to the evolution.
    #[test]
    fn refuses_values_that_no_star_has() {
        let dir = std::env::temp_dir().join(format!("nr-lorene-values-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let tov = Tov::solve(100.0, 2.0, 1.28e-3);
        synthetic(&dir, 21, 1.0, &tov);
        let with = |change: &dyn Fn(&mut Vec<Vec<f64>>)| {
            let mut raw = RawValues::synthetic_tov(&dir.join("points.bin"), &tov).unwrap();
            change(&mut raw.arrays);
            LoreneData::from_raw(raw).map(|_| ())
        };
        with(&|_| ()).unwrap();
        // (the point in the middle of 21³)
        let mid = (10 * 21 + 10) * 21 + 10;
        let cases: [(&dyn Fn(&mut Vec<Vec<f64>>), &str); 7] = [
            (&|a| a[19][mid] = -1.0, "is negative at [0.0, 0.0, 0.0]"),
            (&|a| a[3][mid] = 0.0, "the lapse 0 is not positive"),
            (&|a| a[7][mid] = -1.0, "determinant"),
            (&|a| a[21][mid] = 0.9, "speed"),
            (&|a| a[13][mid] = f64::NAN, "non-finite values at [0.0, 0.0, 0.0]"),
            (&|a| a[19].fill(0.0), "none of the 9261 points holds matter"),
            (&|a| a.iter_mut().for_each(|v| v.clear()), "none of the 0 points holds matter"),
        ];
        for (change, what) in cases {
            let e = with(change).unwrap_err();
            assert!(e.contains(what), "{what}: {e}");
        }
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn refuses_other_constants_and_mixed_stars() {
        let n = 2;
        let mk = |constants: [f64; 4], k2: f64| RawValues {
            constants,
            scalars: [2.0, 0.03, 2.0, k2, 0.0, 45.0, 45.0, 1.6, 1.6, 3.0, 8.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0, 9.0],
            centres: None,
            eos_names: ["a".into(), "b".into()],
            data_file: "x".into(),
            arrays: (0..N_ARRAYS).map(|a| (0..n).map(|p| match a { 0 => p as f64, 3 | 7 | 10 | 12 | 19 | 20 => 1.0, _ => 0.0 }).collect()).collect(),
        };
        let ok = [units::G_SI, units::C_SI, units::MSOL_SI, units::RHONUC_SI];
        assert!(LoreneData::from_raw(mk(ok, 0.03)).is_ok());
        assert!(LoreneData::from_raw(mk([6.674e-11, ok[1], ok[2], ok[3]], 0.03)).unwrap_err().contains("constant G"));
        assert!(LoreneData::from_raw(mk(ok, 0.04)).unwrap_err().contains("not one polytrope"));
    }

    /// The 0.9 benchmark (roadmap 5g) on real data: `NR_LORENE_RUNS` lists run files (comma-separated, `kind =
    /// "lorene"`, one level) whose values lorene-export has written; for each, the constraints (with the fluid
    /// as the source) inside r < 0.9 × half-width and away from the stars' surfaces, the baryon mass and the ADM
    /// mass at several radii, against the data set's own numbers. Run from the directory the files name.
    #[test]
    #[ignore = "needs LORENE values: NR_LORENE_RUNS=a.toml,b.toml (see the guide, Binary neutron stars)"]
    fn lorene_benchmark_on_grids() {
        let Ok(list) = std::env::var("NR_LORENE_RUNS") else { return };
        for f in list.split(',') {
            let rf = crate::run::runfile::parse(&std::fs::read_to_string(f).unwrap()).unwrap();
            let crate::run::runfile::InitialDataSpec::Lorene(spec) = &rf.initial_data else { panic!("{f}: not lorene") };
            let d = LoreneData::read(Path::new(&spec.file)).unwrap();
            let r = crate::run::runner::build(&rf).unwrap();
            let grid = &r.levels[0][0].grid;
            let (n, h) = (grid.n(), grid.h());
            let half = (n - 1) as f64 / 2.0 * h;
            let fluid = crate::hydro::fluid3d::Fluid3d::new(grid, FluidOptions::new(crate::hydro::eos::GammaLaw { gamma: d.info.gamma }, spec.rho_atm), |x| d.primitive(x));
            let u = &fluid.u;
            let src = move |ix: usize, iy: usize, iz: usize, sg: f64| {
                let w = u[(ix * n + iy) * n + iz];
                ((w[4] + w[0]) / sg, [w[1] / sg, w[2] / sg, w[3] / sg])
            };
            let all = grid.constraints_in_shell_with([0.0; 3], 0.0, 0.9 * half, Some(&src));
            // outside both stars (beyond 1.2 radii of either centre), where the data are smooth
            let (hf, mf) = grid.constraint_fields(Some(&src));
            let (c, xs) = ((n - 1) as f64 / 2.0, 0.5 * d.info.separation);
            let rstar = d.info.radii[0].iter().fold(0.0f64, |m, &v| m.max(v));
            let (mut h2, mut m2, mut cnt) = (0.0, 0.0, 0usize);
            let (mut hi2, mut mi2, mut cnti) = (0.0, 0.0, 0usize);
            for p in 0..n * n * n {
                if !hf[p].is_finite() {
                    continue;
                }
                let x = [(p / (n * n)) as f64, ((p / n) % n) as f64, (p % n) as f64].map(|i| (i - c) * h);
                let rr = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
                let ds = [-xs, xs].map(|cx| ((x[0] - cx).powi(2) + x[1] * x[1] + x[2] * x[2]).sqrt());
                if rr < 0.9 * half && ds.iter().all(|&v| v > 1.2 * rstar) {
                    h2 += hf[p] * hf[p];
                    m2 += mf[p] * mf[p];
                    cnt += 1;
                }
                if ds.iter().any(|&v| v < 0.7 * rstar) {
                    hi2 += hf[p] * hf[p];
                    mi2 += mf[p] * mf[p];
                    cnti += 1;
                }
            }
            let masses: Vec<String> = [0.5, 0.6, 0.7, 0.8, 0.9]
                .iter()
                .map(|q| format!("{:.5} (r = {:.1})", adm_mass_conformally_flat(grid, q * half, 24), q * half))
                .collect();
            println!(
                "{f}: h = {h}, n = {n}: H_rms {:.4e}, M_rms {:.4e} (r < {:.1}); outside the stars H {:.4e}, M {:.4e}; inside (0.7 R) H {:.4e}, M {:.4e}; baryon mass {:.6} (data set {:.6}); ADM mass {} (data set {:.6}); adm observer {:.5} (r = {:.1}); polytrope mismatch {:.1e}",
                all.hamiltonian_rms,
                all.momentum_rms,
                0.9 * half,
                (h2 / cnt as f64).sqrt(),
                (m2 / cnt as f64).sqrt(),
                (hi2 / cnti as f64).sqrt(),
                (mi2 / cnti as f64).sqrt(),
                fluid.rest_mass(),
                d.info.baryon_masses[0] + d.info.baryon_masses[1],
                masses.join(", "),
                d.info.adm_mass,
                grid.adm_mass(0.9 * half, 24),
                0.9 * half,
                d.polytrope_mismatch()
            );
        }
    }
}
