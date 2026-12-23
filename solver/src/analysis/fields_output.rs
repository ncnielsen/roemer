//! 3D output for visualisation: the `fields` observer of run files, written as XDMF + HDF5,
//! which ParaView and VisIt open directly.
//!
//! For a run `<name>` and an observer series `<series>` (`fields`, or `fields_<k>` when there are several):
//!
//! ```text
//! <name>_<series>.xmf            one XDMF file (XML) describing every output so far (a temporal collection)
//! <name>_<series>/000000.h5      one HDF5 file per output time (the heavy data), numbered from 0
//!   /level<L>_box<B>/<field>     a 3-D dataset [nz][ny][nx] (a vector: [nz][ny][nx][3]), float64 or float32
//! ```
//!
//! Each refinement box is its own uniform block (`3DCoRectMesh`, geometry `ORIGIN_DXDYDZ` in global coordinates),
//! so nested levels and moving or merging boxes are represented exactly; each output time is a spatial collection
//! of those blocks inside the temporal collection. The data are stored with z the slowest index, as XDMF expects,
//! so the axes appear as x, y, z in the viewers.
//!
//! Every file is written atomically (temporary file, then rename). The XDMF file is rebuilt at every output from
//! two series in the run's main output (`<series>`: t, blocks; `<series>_blocks`: one row per block), which are
//! checkpointed with the rest of it: a resumed run continues the same collection, and a stop and resume writes the
//! same files, byte for byte, as a straight run.
use crate::run::output::RunOutput;
use crate::run::runfile::ObserveSpec;
use crate::spacetime::z4c::{Z_ALPHA, Z_AT, Z_BETA, Z_CHI, Z_GAM, Z_GT, Z_KHAT, Z_THETA};
use crate::spacetime::z4c_grid::{ExternalSource, Z4cGrid};
use std::path::{Path, PathBuf};

/// The fields the observer can write: name, components (1 or 3), and whether it needs the fluid.
pub const FIELDS: [(&str, usize, bool); 36] = [
    ("alpha", 1, false),
    ("chi", 1, false),
    ("psi", 1, false),
    ("K", 1, false),
    ("Khat", 1, false),
    ("Theta", 1, false),
    ("beta", 3, false),
    ("Gamma", 3, false),
    ("gt_xx", 1, false),
    ("gt_xy", 1, false),
    ("gt_xz", 1, false),
    ("gt_yy", 1, false),
    ("gt_yz", 1, false),
    ("gt_zz", 1, false),
    ("At_xx", 1, false),
    ("At_xy", 1, false),
    ("At_xz", 1, false),
    ("At_yy", 1, false),
    ("At_yz", 1, false),
    ("At_zz", 1, false),
    ("H", 1, false),
    ("M", 1, false),
    ("abs_psi4", 1, false),
    ("psi4_re", 1, false),
    ("psi4_im", 1, false),
    ("rho", 1, true),
    ("press", 1, true),
    ("vel", 3, true),
    // the M1 neutrinos (roadmap 0.10): E of ν_e, ν̄_e, ν_x (code units) and their flux factors |F|/E
    ("nu_E", 3, true),
    ("nu_flux_factor", 3, true),
    // the magnetic field (roadmap 0.10; runs with `[fluid] mhd = true`): B^i (Eulerian, code units of
    // mhd::B_UNIT_GAUSS), the comoving b² = b^μ b_μ (twice the magnetic pressure), the discrete ∇·B̃ of the cells
    ("B", 3, true),
    ("b2", 1, true),
    ("divB", 1, true),
    // the first complex field of the matter the boxes carry (roadmap 0.13, visualisations): the boson star's φ, the Proca
    // star's scalar potential Φ; NaN on boxes without matter
    ("phi_re", 1, false),
    ("phi_im", 1, false),
    ("abs_phi", 1, false),
];

/// Fields only a registry table's physics provides ([`crate::run::registry::Physics::fields`]), with what provides them
/// (for the message when a run file asks for one without it).
pub const PHYSICS_FIELDS: [(&str, &str); 2] = [("nu_E", "the M1 transport ([neutrinos] scheme = \"m1\")"), ("nu_flux_factor", "the M1 transport ([neutrinos] scheme = \"m1\")")];

/// The fields that need the magnetic field (`[fluid] mhd = true`).
pub const MAGNETIC_FIELDS: [&str; 3] = ["B", "b2", "divB"];

fn field_info(name: &str) -> Option<(usize, bool)> {
    FIELDS.iter().find(|f| f.0 == name).map(|f| (f.1, f.2))
}

/// The components of a field: those of [`FIELDS`], 1 for another system's own fields (cosmology's).
fn components_of(name: &str) -> usize {
    field_info(name).map_or(1, |i| i.0)
}

/// The columns of the `<series>_blocks` series.
pub const BLOCK_COLUMNS: [&str; 10] = ["output", "level", "box", "x0", "y0", "z0", "dx", "nx", "ny", "nz"];

/// The keys of one `fields` observer.
#[derive(Clone, Debug, PartialEq)]
pub struct FieldsSpec {
    pub fields: Vec<String>,
    /// The levels to write (0-based), coarsest first.
    pub levels: Vec<usize>,
    /// Every `stride`-th point along each axis (1: all).
    pub stride: usize,
    /// 4 (float32) or 8 (float64) bytes per value.
    pub bytes: usize,
    /// Output on a plane only: the axis normal to it (0 = x, 1 = y, 2 = z; `plane = "yz"`, `"xz"`, `"xy"`) and,
    /// from `plane_at`, its coordinate on that axis (`None`: the grid's centre).
    pub plane: Option<(usize, Option<f64>)>,
}

impl FieldsSpec {
    /// Parse the observer's keys for a run of `n_levels` levels (`star`: a fluid run, which adds `rho` to the
    /// default fields and allows the fluid's).
    pub fn parse(o: &ObserveSpec, n_levels: usize, star: bool) -> Result<Self, String> {
        let default: &[&str] = if star { &["alpha", "chi", "K", "H", "rho"] } else { &["alpha", "chi", "K", "H"] };
        Self::parse_with(o, n_levels, default, &|f| match field_info(f) {
            None => Err(format!("fields observer: unknown field '{f}' (one of {})", FIELDS.iter().map(|f| f.0).collect::<Vec<_>>().join(", "))),
            Some((_, true)) if !star => Err(format!("fields observer: '{f}' needs a fluid (initial_data kind = \"tov\")")),
            _ => Ok(()),
        })
    }

    /// [`FieldsSpec::parse`] for a system with its own fields: `default` without the key `fields`, `known` refuses a
    /// name.
    pub(crate) fn parse_with(o: &ObserveSpec, n_levels: usize, default: &[&str], known: &dyn Fn(&str) -> Result<(), String>) -> Result<Self, String> {
        for k in o.keys.keys() {
            if !["fields", "levels", "stride", "precision", "plane", "plane_at"].contains(&k.as_str()) {
                return Err(format!("fields observer: unknown key '{k}' (fields, levels, stride, precision, plane, plane_at)"));
            }
        }
        let fields: Vec<String> = match o.keys.get("fields") {
            None => default.iter().map(|f| f.to_string()).collect(),
            Some(toml::Value::Array(a)) => a.iter().map(|v| v.as_str().map(String::from).ok_or("fields observer: fields must be a list of names")).collect::<Result<_, _>>()?,
            Some(_) => return Err("fields observer: fields must be a list of names, e.g. [\"alpha\", \"chi\"]".into()),
        };
        if fields.is_empty() {
            return Err("fields observer: the list of fields is empty".into());
        }
        for (i, f) in fields.iter().enumerate() {
            known(f)?;
            if fields[..i].contains(f) {
                return Err(format!("fields observer: '{f}' is listed twice"));
            }
        }
        let levels = match o.keys.get("levels") {
            None => (0..n_levels).collect(),
            Some(toml::Value::String(s)) if s == "all" => (0..n_levels).collect(),
            Some(toml::Value::Array(a)) => {
                let mut v = Vec::new();
                for x in a {
                    match x.as_integer() {
                        Some(l) if l >= 1 && (l as usize) <= n_levels => v.push(l as usize - 1),
                        _ => return Err(format!("fields observer: levels must be \"all\" or a list of levels 1 to {n_levels}")),
                    }
                }
                v.sort();
                v.dedup();
                if v.is_empty() {
                    return Err("fields observer: the list of levels is empty".into());
                }
                v
            }
            Some(_) => return Err(format!("fields observer: levels must be \"all\" or a list of levels 1 to {n_levels}")),
        };
        let stride = match o.keys.get("stride") {
            None => 1,
            Some(v) => match v.as_integer() {
                Some(s) if s >= 1 => s as usize,
                _ => return Err("fields observer: stride must be a positive integer".into()),
            },
        };
        let bytes = match o.keys.get("precision").map(|v| v.as_str()) {
            None | Some(Some("double")) => 8,
            Some(Some("single")) => 4,
            _ => return Err("fields observer: precision must be \"double\" or \"single\"".into()),
        };
        let normal = match o.keys.get("plane").map(|v| v.as_str()) {
            None => None,
            Some(Some("yz")) => Some(0),
            Some(Some("xz")) => Some(1),
            Some(Some("xy")) => Some(2),
            _ => return Err("fields observer: plane must be \"xy\", \"xz\" or \"yz\"".into()),
        };
        let at = match o.keys.get("plane_at") {
            None => None,
            Some(v) => match v.as_float().or_else(|| v.as_integer().map(|i| i as f64)) {
                Some(a) if normal.is_some() => Some(a),
                Some(_) => return Err("fields observer: plane_at needs plane".into()),
                None => return Err("fields observer: plane_at must be a number".into()),
            },
        };
        Ok(Self { fields, levels, stride, bytes, plane: normal.map(|a| (a, at)) })
    }

    /// Values per point (vectors count three).
    pub fn components(&self) -> usize {
        self.fields.iter().map(|f| components_of(f)).sum()
    }

    /// Points kept along an axis of `n` points.
    pub fn kept(&self, n: usize) -> usize {
        (n - 1) / self.stride + 1
    }

    /// Points kept on a cubic box of `n` points per side: the plane's or the volume's.
    pub fn kept_points(&self, n: usize) -> usize {
        self.kept(n).pow(if self.plane.is_some() { 2 } else { 3 })
    }
}

/// One box to write: its level and index (0-based), grid, global centre, and the fluid's primitives (ρ, v^i, p) at its
/// points (star runs: the vertex-centred fluid's own, or the cell-centred fluid's averaged to the points) with the
/// matter source for the constraints.
pub struct BoxView<'a> {
    pub level: usize,
    pub index: usize,
    pub grid: &'a Z4cGrid,
    pub origin: [f64; 3],
    pub fluid: Option<&'a [crate::hydro::fluid3d::Prim5]>,
    pub source: Option<&'a ExternalSource<'a>>,
    /// The M1 radiation at the points ([`crate::hydro::fluid_cells::CellFluid::rad_points`]: E per species, then |F|/E).
    pub rad: Option<&'a [[f64; 6]]>,
    /// The magnetic field at the points, (B^x, B^y, B^z, b², ∇·B̃) (magnetised runs: the cells' values averaged to the
    /// points as the fluid's are).
    pub magnetic: Option<&'a [[f64; 5]]>,
}

/// One block's data: per field its values, z slowest ([nz][ny][nx], a vector's three components innermost).
pub(crate) struct Block {
    pub(crate) level: usize,
    pub(crate) index: usize,
    pub(crate) x0: [f64; 3],
    pub(crate) dx: f64,
    pub(crate) dims: [usize; 3],
    pub(crate) data: Vec<(String, Vec<f64>)>,
}

/// The `fields` observer: writes one HDF5 file per output and keeps the XDMF file up to date.
#[derive(Clone, Debug)]
pub struct FieldsObserver {
    pub spec: FieldsSpec,
    /// The series name in the run's output (`fields`, `fields_3`, …).
    pub series: String,
    /// `<name>_<series>`: the XDMF file's stem and the folder of the HDF5 files.
    pub stem: String,
    pub out_dir: PathBuf,
    /// Where Ψ₄'s tetrad is centred (the grid's centre).
    pub centre: [f64; 3],
}

impl FieldsObserver {
    pub fn new(o: &ObserveSpec, series: &str, run_name: &str, out_dir: &Path, n_levels: usize, star: bool, centre: [f64; 3]) -> Result<Self, String> {
        Ok(Self::with_spec(FieldsSpec::parse(o, n_levels, star)?, series, run_name, out_dir, centre))
    }

    /// The observer with keys already read.
    pub(crate) fn with_spec(spec: FieldsSpec, series: &str, run_name: &str, out_dir: &Path, centre: [f64; 3]) -> Self {
        Self { spec, series: series.to_string(), stem: format!("{run_name}_{series}"), out_dir: out_dir.to_path_buf(), centre }
    }

    /// Declare the two series that describe the outputs.
    pub fn declare(&self, out: &mut RunOutput) {
        out.declare(&self.series, &["t", "blocks"]);
        out.declare(&self.blocks_series(), &BLOCK_COLUMNS);
    }

    fn blocks_series(&self) -> String {
        format!("{}_blocks", self.series)
    }

    /// The XDMF file.
    pub fn xdmf_path(&self) -> PathBuf {
        self.out_dir.join(format!("{}.xmf", self.stem))
    }

    /// The HDF5 file of output `k`, relative to the output folder.
    pub fn h5_name(&self, k: usize) -> String {
        format!("{}/{k:06}.h5", self.stem)
    }

    /// Write output at time `t` from `boxes` (those of the chosen levels are kept), record it in `out` and
    /// rewrite the XDMF file.
    pub fn observe(&self, out: &mut RunOutput, t: f64, boxes: &[BoxView]) -> Result<(), String> {
        let blocks: Vec<Block> = boxes.iter().filter(|b| self.spec.levels.contains(&b.level)).filter_map(|b| self.sample(b)).collect();
        self.write(out, t, &blocks)
    }

    /// Write output at time `t` from sampled blocks: the HDF5 file, the two series and the XDMF file.
    pub(crate) fn write(&self, out: &mut RunOutput, t: f64, blocks: &[Block]) -> Result<(), String> {
        let k = out.series(&self.series).map_or(0, |s| s.rows.len());
        let dir = self.out_dir.join(&self.stem);
        std::fs::create_dir_all(&dir).map_err(|e| format!("{}: {e}", dir.display()))?;
        write_atomic(&self.out_dir.join(self.h5_name(k)), &self.h5_bytes(t, blocks)?)?;
        out.push(&self.series, &[t, blocks.len() as f64]);
        for b in blocks {
            out.push(&self.blocks_series(), &[k as f64, (b.level + 1) as f64, (b.index + 1) as f64, b.x0[0], b.x0[1], b.x0[2], b.dx, b.dims[0] as f64, b.dims[1] as f64, b.dims[2] as f64]);
        }
        write_atomic(&self.xdmf_path(), self.xdmf(out).as_bytes())
    }

    /// The values of the chosen fields on box `b`, every `stride`-th point, z slowest; with a plane, on the layer
    /// of points nearest to it (`None` if the plane misses the box by more than half a cell).
    fn sample(&self, b: &BoxView) -> Option<Block> {
        let g = b.grid;
        let [nx, ny, nz] = g.dims();
        let s = self.spec.stride;
        // the indices kept along each axis
        let mut idx: [Vec<usize>; 3] = [(0..nx).step_by(s).collect(), (0..ny).step_by(s).collect(), (0..nz).step_by(s).collect()];
        if let Some((a, at)) = self.spec.plane {
            let at = at.unwrap_or(self.centre[a]);
            let k = ((at - b.origin[a] - g.coord(0)) / g.h()).round();
            if k < 0.0 || k > ([nx, ny, nz][a] - 1) as f64 {
                return None;
            }
            idx[a] = vec![k as usize];
        }
        let x0: [f64; 3] = std::array::from_fn(|a| b.origin[a] + g.coord(idx[a][0]));
        let dims = [idx[0].len(), idx[1].len(), idx[2].len()];
        // the points in output order (z slowest, x fastest)
        let mut pts: Vec<[usize; 3]> = Vec::with_capacity(dims[0] * dims[1] * dims[2]);
        for &iz in &idx[2] {
            for &iy in &idx[1] {
                pts.extend(idx[0].iter().map(|&ix| [ix, iy, iz]));
            }
        }
        let at = |p: &[usize; 3]| (p[0] * ny + p[1]) * nz + p[2];
        let constraints = self.spec.fields.iter().any(|f| f == "H" || f == "M").then(|| g.constraint_fields(b.source));
        let psi4: Option<Vec<[f64; 2]>> = self.spec.fields.iter().any(|f| f.contains("psi4")).then(|| {
            use rayon::prelude::*;
            let ok = g.weyl_range();
            let rel: [f64; 3] = std::array::from_fn(|a| b.origin[a] - self.centre[a]);
            pts.par_iter().map(|p| if p.iter().all(|i| ok.contains(i)) { psi4_at(g, *p, rel) } else { [f64::NAN; 2] }).collect()
        });
        // the matter's fields follow the Z4c fields at every point (boson and Proca stars: the complex field first)
        let stride = g.raw().len() / (nx * ny * nz);
        let mut data = Vec::new();
        for f in &self.spec.fields {
            let (nc, _) = field_info(f).unwrap();
            let mut v = Vec::with_capacity(pts.len() * nc);
            for (q, pt) in pts.iter().enumerate() {
                let [ix, iy, iz] = *pt;
                let p = at(pt);
                let get = |c: usize| g.get(ix, iy, iz, c);
                let fluid = |c: usize| b.fluid.map_or(f64::NAN, |fl| fl[p][c]);
                let rad = |c: usize| b.rad.map_or(f64::NAN, |r| r[p][c]);
                let mag = |c: usize| b.magnetic.map_or(f64::NAN, |m| m[p][c]);
                let matter = |c: usize| if stride >= crate::spacetime::z4c::Z4C_FIELDS + 2 { get(crate::spacetime::z4c::Z4C_FIELDS + c) } else { f64::NAN };
                match f.as_str() {
                    "alpha" => v.push(get(Z_ALPHA)),
                    "chi" => v.push(get(Z_CHI)),
                    "psi" => v.push(get(Z_CHI).powf(-0.25)),
                    "K" => v.push(get(Z_KHAT) + 2.0 * get(Z_THETA)),
                    "Khat" => v.push(get(Z_KHAT)),
                    "Theta" => v.push(get(Z_THETA)),
                    "beta" => v.extend((0..3).map(|c| get(Z_BETA + c))),
                    "Gamma" => v.extend((0..3).map(|c| get(Z_GAM + c))),
                    "H" => v.push(constraints.as_ref().unwrap().0[p]),
                    "M" => v.push(constraints.as_ref().unwrap().1[p]),
                    "abs_psi4" => {
                        let w = psi4.as_ref().unwrap()[q];
                        v.push((w[0] * w[0] + w[1] * w[1]).sqrt())
                    }
                    "psi4_re" => v.push(psi4.as_ref().unwrap()[q][0]),
                    "psi4_im" => v.push(psi4.as_ref().unwrap()[q][1]),
                    "rho" => v.push(fluid(0)),
                    "press" => v.push(fluid(4)),
                    "vel" => v.extend((1..4).map(fluid)),
                    "nu_E" => v.extend((0..3).map(rad)),
                    "nu_flux_factor" => v.extend((3..6).map(rad)),
                    "B" => v.extend((0..3).map(mag)),
                    "b2" => v.push(mag(3)),
                    "divB" => v.push(mag(4)),
                    "phi_re" => v.push(matter(0)),
                    "phi_im" => v.push(matter(1)),
                    // (not `hypot`: its symbol would make the Python wheel need glibc 2.35)
                    "abs_phi" => v.push((matter(0) * matter(0) + matter(1) * matter(1)).sqrt()),
                    other => {
                        let c = ["xx", "xy", "xz", "yy", "yz", "zz"].iter().position(|s| other.ends_with(s)).unwrap();
                        v.push(get(if other.starts_with("gt") { Z_GT } else { Z_AT } + c));
                    }
                }
            }
            data.push((f.clone(), v));
        }
        Some(Block { level: b.level, index: b.index, x0, dx: g.h() * s as f64, dims, data })
    }

    fn h5_bytes(&self, t: f64, blocks: &[Block]) -> Result<Vec<u8>, String> {
        use hdf5_pure::{AttrValue, FileBuilder};
        let mut fb = FileBuilder::new();
        fb.set_attr(crate::run::output::FORMAT_KEY, AttrValue::I64(crate::run::output::OUTPUT_FORMAT));
        fb.set_attr("time", AttrValue::F64(t));
        for b in blocks {
            let mut g = fb.create_group(&block_name(b.level, b.index));
            g.set_attr("origin_xyz", AttrValue::F64Array(b.x0.to_vec()));
            g.set_attr("spacing", AttrValue::F64(b.dx));
            for (name, v) in &b.data {
                let nc = components_of(name);
                let mut shape = vec![b.dims[2] as u64, b.dims[1] as u64, b.dims[0] as u64];
                if nc > 1 {
                    shape.push(nc as u64);
                }
                let d = g.create_dataset(name);
                if self.spec.bytes == 4 {
                    let w: Vec<f32> = v.iter().map(|x| *x as f32).collect();
                    d.with_f32_data(&w).with_shape(&shape);
                } else {
                    d.with_f64_data(v).with_shape(&shape);
                }
            }
            fb.add_group(g.finish());
        }
        fb.finish().map_err(|e| format!("HDF5: {e}"))
    }

    /// The XDMF document for every output recorded in `out`.
    pub fn xdmf(&self, out: &RunOutput) -> String {
        let empty = crate::run::output::Series::default();
        let times = out.series(&self.series).unwrap_or(&empty);
        let blocks = out.series(&self.blocks_series()).unwrap_or(&empty);
        let prec = self.spec.bytes;
        let mut x = String::from("<?xml version=\"1.0\" ?>\n<!DOCTYPE Xdmf SYSTEM \"Xdmf.dtd\" []>\n<Xdmf Version=\"2.0\">\n <Domain>\n");
        x += &format!("  <Grid Name=\"{}\" GridType=\"Collection\" CollectionType=\"Temporal\">\n", self.stem);
        for (k, row) in times.rows.iter().enumerate() {
            x += &format!("   <Grid Name=\"output{k:06}\" GridType=\"Collection\" CollectionType=\"Spatial\">\n    <Time Value=\"{:?}\" />\n", row[0]);
            let file = self.h5_name(k);
            for b in blocks.rows.iter().filter(|b| b[0] as usize == k) {
                let name = block_name(b[1] as usize - 1, b[2] as usize - 1);
                let dims = format!("{} {} {}", b[9] as usize, b[8] as usize, b[7] as usize);
                x += &format!("    <Grid Name=\"{name}\" GridType=\"Uniform\">\n");
                x += &format!("     <Topology TopologyType=\"3DCoRectMesh\" Dimensions=\"{dims}\" />\n");
                x += "     <Geometry GeometryType=\"ORIGIN_DXDYDZ\">\n";
                x += &format!("      <DataItem Name=\"Origin\" Dimensions=\"3\" NumberType=\"Float\" Precision=\"8\" Format=\"XML\">{:?} {:?} {:?}</DataItem>\n", b[5], b[4], b[3]);
                x += &format!("      <DataItem Name=\"Spacing\" Dimensions=\"3\" NumberType=\"Float\" Precision=\"8\" Format=\"XML\">{:?} {:?} {:?}</DataItem>\n", b[6], b[6], b[6]);
                x += "     </Geometry>\n";
                for f in &self.spec.fields {
                    let nc = components_of(f);
                    let (kind, d) = if nc == 1 { ("Scalar", dims.clone()) } else { ("Vector", format!("{dims} {nc}")) };
                    x += &format!("     <Attribute Name=\"{f}\" AttributeType=\"{kind}\" Center=\"Node\">\n");
                    x += &format!("      <DataItem Dimensions=\"{d}\" NumberType=\"Float\" Precision=\"{prec}\" Format=\"HDF\">{file}:/{name}/{f}</DataItem>\n");
                    x += "     </Attribute>\n";
                }
                x += "    </Grid>\n";
            }
            x += "   </Grid>\n";
        }
        x += "  </Grid>\n </Domain>\n</Xdmf>\n";
        x
    }
}

/// Ψ₄ (Re, Im) at grid point `p` of `g`, a point of [`Z4cGrid::weyl_range`] in each direction: the Weyl parts
/// there ([`Z4cGrid::weyl_at`], equal to [`Z4cGrid::weyl_fields`]) contracted with the tetrad of the wave
/// extraction ([`crate::analysis::psi4::psi4_from_eb`]), centred on the point `−rel` of the grid's own coordinates (`rel`: the
/// grid's origin minus the extraction centre; zero for the box the `waves` observer uses, so the two are
/// computationally equivalent, identical to the last bit).
pub fn psi4_at(g: &Z4cGrid, p: [usize; 3], rel: [f64; 3]) -> [f64; 2] {
    let (e, b) = g.weyl_at(p[0], p[1], p[2]);
    crate::analysis::psi4::psi4_from_eb(&e, &b, &g.physical_metric_at(p[0], p[1], p[2]), std::array::from_fn(|a| rel[a] + g.coord(p[a])))
}

/// The group of a block: `level<L>_box<B>`, counted from 1.
pub fn block_name(level: usize, index: usize) -> String {
    format!("level{}_box{}", level + 1, index + 1)
}

fn write_atomic(path: &Path, bytes: &[u8]) -> Result<(), String> {
    let mut tmp = path.as_os_str().to_owned();
    tmp.push(".tmp");
    let tmp = PathBuf::from(tmp);
    std::fs::write(&tmp, bytes).map_err(|e| format!("{}: {e}", tmp.display()))?;
    std::fs::rename(&tmp, path).map_err(|e| format!("{}: {e}", path.display()))
}

/// Bytes per output of a `fields` observer and the number of outputs, for `roemer check`: `boxes` lists the
/// points per side of every box of every level (0-based level, points).
pub fn disk_estimate(spec: &FieldsSpec, boxes: &[(usize, usize)], every: f64, t_end: f64) -> (f64, usize) {
    let per_value = spec.bytes as f64 * spec.components() as f64;
    let bytes: f64 = boxes.iter().filter(|(l, _)| spec.levels.contains(l)).map(|(_, n)| spec.kept_points(*n) as f64 * per_value).sum();
    let outputs = if every > 0.0 { (t_end / every + 1e-9).floor() as usize + 1 } else { 1 };
    (bytes, outputs)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::run::runner::{build, describe, run, run_with, validate, RunOptions};

    /// A minimal XML reader for the tests (elements, attributes, text; no entities): enough to check the XDMF
    /// files without a new dependency.
    #[derive(Debug)]
    struct El {
        name: String,
        attrs: Vec<(String, String)>,
        text: String,
        children: Vec<El>,
    }

    impl El {
        fn attr(&self, k: &str) -> &str {
            self.attrs.iter().find(|a| a.0 == k).map(|a| a.1.as_str()).unwrap_or_else(|| panic!("<{}> has no {k}", self.name))
        }
        fn all(&self, name: &str) -> Vec<&El> {
            self.children.iter().filter(|c| c.name == name).collect()
        }
        fn one(&self, name: &str) -> &El {
            let v = self.all(name);
            assert_eq!(v.len(), 1, "<{}> should hold one <{name}>", self.name);
            v[0]
        }
    }

    fn parse_xml(s: &str) -> El {
        let mut stack = vec![El { name: "#doc".into(), attrs: vec![], text: String::new(), children: vec![] }];
        let mut rest = s;
        while let Some(lt) = rest.find('<') {
            stack.last_mut().unwrap().text += rest[..lt].trim();
            rest = &rest[lt..];
            let gt = rest.find('>').expect("unclosed tag");
            let tag = &rest[1..gt];
            rest = &rest[gt + 1..];
            if tag.starts_with('?') || tag.starts_with('!') {
                continue;
            }
            if let Some(name) = tag.strip_prefix('/') {
                let el = stack.pop().unwrap();
                assert_eq!(el.name, name.trim(), "mismatched closing tag");
                stack.last_mut().unwrap().children.push(el);
                continue;
            }
            let self_closing = tag.ends_with('/');
            let tag = tag.trim_end_matches('/').trim();
            let (name, mut a) = tag.split_once(char::is_whitespace).unwrap_or((tag, ""));
            let mut attrs = Vec::new();
            while let Some(eq) = a.find('=') {
                let key = a[..eq].trim().to_string();
                let v = a[eq + 1..].trim_start();
                assert!(v.starts_with('"'), "unquoted attribute {key}");
                let end = v[1..].find('"').unwrap() + 1;
                attrs.push((key, v[1..end].to_string()));
                a = &v[end + 1..];
            }
            let el = El { name: name.to_string(), attrs, text: String::new(), children: vec![] };
            if self_closing {
                stack.last_mut().unwrap().children.push(el);
            } else {
                stack.push(el);
            }
        }
        assert_eq!(stack.len(), 1, "unclosed elements");
        stack.pop().unwrap()
    }

    fn nums(s: &str) -> Vec<f64> {
        s.split_whitespace().map(|v| v.parse().unwrap()).collect()
    }

    /// Read one block attribute's data through the XDMF reference (`file:/group/dataset`), with its shape.
    fn read_item(dir: &Path, item: &El) -> (Vec<u64>, Vec<f64>) {
        let (file, path) = item.text.split_once(':').unwrap();
        let f = hdf5_pure::File::open(dir.join(file)).unwrap();
        assert!(matches!(f.root().attrs().unwrap()["output_format"], hdf5_pure::AttrValue::I64(1)));
        let d = f.dataset(path.trim_start_matches('/')).unwrap();
        let v = match item.attr("Precision") {
            "8" => d.read_f64().unwrap(),
            "4" => d.read_f32().unwrap().into_iter().map(|x| x as f64).collect(),
            p => panic!("precision {p}"),
        };
        (d.shape().unwrap(), v)
    }

    const BINARY: &str = r#"
format = 2
[grid]
spacing = 0.8
points = 29
levels = 3
chains_from = 2
chain_points = 17
[initial_data]
kind = "punctures"
[[initial_data.puncture]]
mass = 0.5
position = [-1.95, 0.35, -0.15]
[[initial_data.puncture]]
mass = 0.4
position = [1.95, -0.25, 0.45]
[gauge]
initial_lapse = "pre-collapsed"
[evolution]
t_end = 0.4
[[observe]]
kind = "fields"
every = 0.2
fields = ["alpha", "chi", "psi", "K", "beta", "H", "M", "gt_xy", "abs_psi4"]
[[observe]]
kind = "fields"
every = 0.4
levels = [1, 3]
stride = 2
precision = "single"
"#;

    /// The XDMF file parses as XML and describes every output and box; the HDF5 data it points to, read back with
    /// the crate, equal the grid's values (computationally equivalent at t = 0, against the initial data built again),
    /// the geometry puts every point where it is (χ against the Brill–Lindquist formula at the XDMF coordinates), and
    /// the thinned, single-precision observer holds the chosen levels only.
    #[test]
    fn xdmf_and_hdf5_describe_the_grid() {
        let rf = crate::run::runfile::parse(BINARY).unwrap();
        validate(&rf).unwrap();
        assert!(describe(&rf).contains("3D output (observer 1)"), "{}", describe(&rf));
        let dir = std::env::temp_dir().join(format!("nr_fields_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        run(&rf, "bbh", &dir, &[], |_| {}).unwrap();
        let tree = build(&rf).unwrap();
        let doc = parse_xml(&std::fs::read_to_string(dir.join("bbh_fields_1.xmf")).unwrap());
        let temporal = doc.one("Xdmf").one("Domain").one("Grid");
        assert_eq!((temporal.attr("GridType"), temporal.attr("CollectionType")), ("Collection", "Temporal"));
        let outputs = temporal.all("Grid");
        assert_eq!(outputs.len(), 3);
        let bl = |x: [f64; 3]| {
            let psi = 1.0 + 0.5 / (2.0 * ((x[0] + 1.95).powi(2) + (x[1] - 0.35).powi(2) + (x[2] + 0.15).powi(2)).sqrt()) + 0.4 / (2.0 * ((x[0] - 1.95).powi(2) + (x[1] + 0.25).powi(2) + (x[2] - 0.45).powi(2)).sqrt());
            psi.powi(-4)
        };
        let mut worst_chi = 0.0f64;
        for (k, out) in outputs.iter().enumerate() {
            assert_eq!(out.attr("CollectionType"), "Spatial");
            assert_eq!(nums(out.one("Time").attr("Value"))[0], k as f64 * 0.2);
            let blocks = out.all("Grid");
            assert_eq!(blocks.len(), 4, "levels 1 and 2 one box each, level 3 one per puncture");
            for b in blocks {
                let name = b.attr("Name");
                let (l, i) = name.trim_start_matches("level").split_once("_box").unwrap();
                let (l, i): (usize, usize) = (l.parse::<usize>().unwrap() - 1, i.parse::<usize>().unwrap() - 1);
                let node = &tree.levels[l][i];
                let n = node.grid.n();
                let topo = b.one("Topology");
                assert_eq!(topo.attr("TopologyType"), "3DCoRectMesh");
                assert_eq!(nums(topo.attr("Dimensions")), [n as f64; 3]);
                let (cons, weyl) = if k == 0 { (node.grid.constraint_fields(None), node.grid.weyl_fields()) } else { Default::default() };
                let geo = b.one("Geometry");
                assert_eq!(geo.attr("GeometryType"), "ORIGIN_DXDYDZ");
                let items = geo.all("DataItem");
                let (ozyx, dzyx) = (nums(&items[0].text), nums(&items[1].text));
                assert_eq!(dzyx, [node.grid.h(); 3]);
                for attr in b.all("Attribute") {
                    let f = attr.attr("Name");
                    let item = attr.one("DataItem");
                    assert_eq!(item.attr("Format"), "HDF");
                    let (shape, v) = read_item(&dir, item);
                    let nc = if f == "beta" { 3 } else { 1 };
                    assert_eq!(shape, if nc == 3 { vec![n as u64, n as u64, n as u64, 3] } else { vec![n as u64; 3] });
                    assert_eq!(nums(item.attr("Dimensions")).len(), shape.len());
                    // z slowest: v[((iz·ny + iy)·nx + ix)·nc + c]
                    for iz in 0..n {
                        for iy in 0..n {
                            for ix in 0..n {
                                let at = |c: usize| v[((iz * n + iy) * n + ix) * nc + c];
                                let x = [ozyx[2] + ix as f64 * dzyx[2], ozyx[1] + iy as f64 * dzyx[1], ozyx[0] + iz as f64 * dzyx[0]];
                                if f == "chi" {
                                    worst_chi = worst_chi.max((at(0) - bl(x)).abs());
                                }
                                if k > 0 {
                                    continue;
                                }
                                let p = (ix * n + iy) * n + iz;
                                let g = |c: usize| node.grid.get(ix, iy, iz, c);
                                let want = match f {
                                    "alpha" => g(Z_ALPHA),
                                    "chi" => g(Z_CHI),
                                    "psi" => g(Z_CHI).powf(-0.25),
                                    "K" => g(Z_KHAT) + 2.0 * g(Z_THETA),
                                    "gt_xy" => g(Z_GT + 1),
                                    "H" => cons.0[p],
                                    "M" => cons.1[p],
                                    "abs_psi4" => {
                                        let ok = node.grid.weyl_range();
                                        if [ix, iy, iz].iter().all(|i| ok.contains(i)) {
                                            let e: [f64; 6] = std::array::from_fn(|c| weyl[12 * p + c]);
                                            let bw: [f64; 6] = std::array::from_fn(|c| weyl[12 * p + 6 + c]);
                                            let xl = [node.origin[0] + node.grid.coord(ix), node.origin[1] + node.grid.coord(iy), node.origin[2] + node.grid.coord(iz)];
                                            let q = crate::analysis::psi4::psi4_from_eb(&e, &bw, &node.grid.physical_metric_at(ix, iy, iz), xl);
                                            (q[0] * q[0] + q[1] * q[1]).sqrt()
                                        } else {
                                            f64::NAN
                                        }
                                    }
                                    "beta" => {
                                        for c in 0..3 {
                                            assert_eq!(at(c).to_bits(), g(Z_BETA + c).to_bits());
                                        }
                                        continue;
                                    }
                                    other => panic!("field {other}"),
                                };
                                assert_eq!(at(0).to_bits(), want.to_bits(), "{name} {f} at {ix} {iy} {iz}");
                            }
                        }
                    }
                }
            }
        }
        // χ is the evolved field, so after t = 0 it moves a little away from the initial data; at t = 0 it is the
        // formula at the coordinates the XDMF file gives (any mix-up of axes or origin would show at order 1)
        println!("χ against Brill–Lindquist at the XDMF coordinates: max difference {worst_chi:.2e}");
        assert!(worst_chi < 0.05);
        let doc0 = parse_xml(&std::fs::read_to_string(dir.join("bbh_fields_1.xmf")).unwrap());
        let first = doc0.one("Xdmf").one("Domain").one("Grid").all("Grid")[0];
        for b in first.all("Grid") {
            let geo = b.one("Geometry").all("DataItem");
            let (o, d) = (nums(&geo[0].text), nums(&geo[1].text));
            let n = nums(b.one("Topology").attr("Dimensions"))[0] as usize;
            let chi = b.all("Attribute").into_iter().find(|a| a.attr("Name") == "chi").unwrap();
            let (_, v) = read_item(&dir, chi.one("DataItem"));
            for iz in 0..n {
                for iy in 0..n {
                    for ix in 0..n {
                        let x = [o[2] + ix as f64 * d[2], o[1] + iy as f64 * d[1], o[0] + iz as f64 * d[0]];
                        let want = bl(x);
                        assert!((v[(iz * n + iy) * n + ix] - want).abs() < 1e-12 * want.abs().max(1.0), "{} at {x:?}", b.attr("Name"));
                    }
                }
            }
        }
        // the second observer: levels 1 and 3, every second point, float32, outputs at t = 0 and 0.4
        let doc2 = parse_xml(&std::fs::read_to_string(dir.join("bbh_fields_2.xmf")).unwrap());
        let outs = doc2.one("Xdmf").one("Domain").one("Grid").all("Grid");
        assert_eq!(outs.len(), 2);
        let names: Vec<&str> = outs[0].all("Grid").iter().map(|b| b.attr("Name")).collect();
        assert_eq!(names, ["level1_box1", "level3_box1", "level3_box2"]);
        let fields: Vec<&str> = outs[0].all("Grid")[0].all("Attribute").iter().map(|a| a.attr("Name")).collect();
        assert_eq!(fields, ["alpha", "chi", "K", "H"]);
        let b0 = outs[0].all("Grid")[0];
        assert_eq!(nums(b0.one("Topology").attr("Dimensions")), [15.0; 3]);
        assert_eq!(nums(&b0.one("Geometry").all("DataItem")[1].text), [1.6; 3]);
        let alpha = b0.all("Attribute")[0].one("DataItem");
        assert_eq!(alpha.attr("Precision"), "4");
        let (_, v) = read_item(&dir, alpha);
        let g = &tree.levels[0][0].grid;
        for (iz, iy, ix) in [(0, 0, 0), (3, 7, 11), (14, 14, 14)] {
            assert_eq!(v[(iz * 15 + iy) * 15 + ix], g.get(2 * ix, 2 * iy, 2 * iz, Z_ALPHA) as f32 as f64);
        }
        // the main output describes the same outputs
        let o = RunOutput::read(&dir.join("bbh.h5")).unwrap();
        assert_eq!(o.series("fields_1").unwrap().rows.len(), 3);
        assert_eq!(o.series("fields_1_blocks").unwrap().rows.len(), 12);
        std::fs::remove_dir_all(&dir).ok();
    }

    /// Stop with a checkpoint, resume: every 3D file (XDMF and HDF5) equals the straight run's byte for byte.
    #[test]
    fn stop_and_resume_writes_the_same_files() {
        let text = BINARY.replace("t_end = 0.4", "t_end = 0.8");
        let rf = crate::run::runfile::parse(&text).unwrap();
        let base = std::env::temp_dir().join(format!("nr_fields_resume_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&base);
        let (a, b) = (base.join("straight"), base.join("resumed"));
        run(&rf, "bbh", &a, &[], |_| {}).unwrap();
        run_with(&rf, "bbh", &b, &[], &RunOptions { checkpoint_minutes: 1e9, stop_after_steps: Some(3), ..Default::default() }, |_| {}).unwrap();
        // the collection so far lists the outputs before the stop
        let partial = std::fs::read_to_string(b.join("bbh_fields_1.xmf")).unwrap();
        assert_eq!(parse_xml(&partial).one("Xdmf").one("Domain").one("Grid").all("Grid").len(), 3);
        run(&rf, "bbh", &b, &[], |_| {}).unwrap();
        let mut files = Vec::new();
        for stem in ["bbh_fields_1", "bbh_fields_2"] {
            files.push(format!("{stem}.xmf"));
            for e in std::fs::read_dir(a.join(stem)).unwrap().flatten() {
                files.push(format!("{stem}/{}", e.file_name().to_string_lossy()));
            }
        }
        assert_eq!(files.len(), 2 + 5 + 3);
        for f in &files {
            assert_eq!(std::fs::read(a.join(f)).unwrap(), std::fs::read(b.join(f)).unwrap(), "{f} differs after a resume");
        }
        std::fs::remove_dir_all(&base).ok();
    }

    /// Output on the plane z = 0 of every level: each box the plane cuts is one layer of points (XDMF dimensions
    /// 1 × n × n, the layer's z in the geometry), the boxes it misses are left out, and the values read back equal
    /// the grid's layer, computationally equivalent at t = 0, Ψ₄ (`psi4_re`, `psi4_im`) included: against `weyl_fields`
    /// and the extraction's tetrad, the `waves` observer's path, and NaN where its stencil would leave the box.
    #[test]
    fn plane_output_reads_back() {
        let text = format!("{BINARY}[[observe]]\nkind = \"fields\"\nevery = 0.2\nfields = [\"alpha\", \"chi\", \"psi4_re\", \"psi4_im\"]\nplane = \"xy\"\n");
        let rf = crate::run::runfile::parse(&text).unwrap();
        validate(&rf).unwrap();
        let dir = std::env::temp_dir().join(format!("nr_fields_plane_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        run(&rf, "bbh", &dir, &[], |_| {}).unwrap();
        let tree = build(&rf).unwrap();
        let doc = parse_xml(&std::fs::read_to_string(dir.join("bbh_fields_3.xmf")).unwrap());
        let outputs = doc.one("Xdmf").one("Domain").one("Grid").all("Grid");
        assert_eq!(outputs.len(), 3);
        let mut finite_psi4 = 0;
        // at t = 0: every box whose z range holds the plane (to half a cell)
        let blocks = outputs[0].all("Grid");
        let want: Vec<String> = (0..3)
            .flat_map(|l| (0..tree.levels[l].len()).map(move |b| (l, b)))
            .filter(|&(l, b)| {
                let node = &tree.levels[l][b];
                let k = ((0.0 - node.origin[2] - node.grid.coord(0)) / node.grid.h()).round();
                k >= 0.0 && k <= (node.grid.n() - 1) as f64
            })
            .map(|(l, b)| block_name(l, b))
            .collect();
        assert_eq!(blocks.iter().map(|b| b.attr("Name").to_string()).collect::<Vec<_>>(), want);
        for b in blocks {
            let (l, i) = b.attr("Name").trim_start_matches("level").split_once("_box").unwrap();
            let node = &tree.levels[l.parse::<usize>().unwrap() - 1][i.parse::<usize>().unwrap() - 1];
            let (g, n) = (&node.grid, node.grid.n());
            assert_eq!(nums(b.one("Topology").attr("Dimensions")), [1.0, n as f64, n as f64]);
            let o = nums(&b.one("Geometry").all("DataItem")[0].text);
            let kz = ((o[0] - node.origin[2] - g.coord(0)) / g.h()).round() as usize;
            assert_eq!(o[0], node.origin[2] + g.coord(kz));
            assert!(o[0].abs() <= 0.5 * g.h() + 1e-12, "the layer at z = {} for a spacing {}", o[0], g.h());
            let weyl = g.weyl_fields();
            let ok = g.weyl_range();
            for attr in b.all("Attribute") {
                let f = attr.attr("Name");
                let (shape, v) = read_item(&dir, attr.one("DataItem"));
                assert_eq!(shape, [1, n as u64, n as u64]);
                for iy in 0..n {
                    for ix in 0..n {
                        let got = v[iy * n + ix];
                        let p = (ix * n + iy) * n + kz;
                        let want = match f {
                            "alpha" => g.get(ix, iy, kz, Z_ALPHA),
                            "chi" => g.get(ix, iy, kz, Z_CHI),
                            _ if [ix, iy, kz].iter().all(|i| ok.contains(i)) => {
                                let e: [f64; 6] = std::array::from_fn(|c| weyl[12 * p + c]);
                                let bw: [f64; 6] = std::array::from_fn(|c| weyl[12 * p + 6 + c]);
                                let x = [node.origin[0] + g.coord(ix), node.origin[1] + g.coord(iy), node.origin[2] + g.coord(kz)];
                                finite_psi4 += 1;
                                crate::analysis::psi4::psi4_from_eb(&e, &bw, &g.physical_metric_at(ix, iy, kz), x)[if f == "psi4_re" { 0 } else { 1 }]
                            }
                            _ => f64::NAN,
                        };
                        assert_eq!(got.to_bits(), want.to_bits(), "{} {f} at {ix} {iy}", b.attr("Name"));
                    }
                }
            }
        }
        assert!(finite_psi4 > 1000);
        // the main output records one layer per block
        let o = RunOutput::read(&dir.join("bbh.h5")).unwrap();
        assert!(o.series("fields_3_blocks").unwrap().rows.iter().all(|r| r[9] == 1.0));
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn refuses_bad_keys() {
        let err = |extra: &str| validate(&crate::run::runfile::parse(&BINARY.replace("stride = 2", &format!("stride = 2\n{extra}"))).unwrap()).unwrap_err();
        assert!(err("fields = [\"alpha\", \"lapse\"]").contains("unknown field 'lapse'"));
        assert!(err("fields = [\"rho\"]").contains("needs a fluid"));
        assert!(validate(&crate::run::runfile::parse(&BINARY.replace("levels = [1, 3]", "levels = [4]")).unwrap()).unwrap_err().contains("levels 1 to 3"));
        assert!(validate(&crate::run::runfile::parse(&BINARY.replace("stride = 2", "stride = 0")).unwrap()).unwrap_err().contains("stride"));
        // unknown keys and wrong types are refused when the run file is read (runfile::OBSERVER_KEYS)
        let parse_err = |extra: &str| crate::run::runfile::parse(&BINARY.replace("stride = 2", &format!("stride = 2\n{extra}"))).unwrap_err();
        assert!(parse_err("colour = 1").contains("fields: unknown key 'colour'"));
        assert!(parse_err("plane_at = \"top\"").contains("plane_at must be a number"));
        assert!(err("plane = \"z\"").contains("plane must be"));
        assert!(err("plane_at = 1.0").contains("plane_at needs plane"));
        assert!(validate(&crate::run::runfile::parse(&BINARY.replace("stride = 2", "stride = 2\nplane = \"xz\"\nplane_at = 0.5")).unwrap()).is_ok());
        // a plane beside the grid: outputs without a point
        assert!(err("plane = \"xz\"\nplane_at = 1000.0").contains("plane_at = 1000 lies outside the levels to write"));
        let rf = crate::run::runfile::parse(&BINARY.replace("levels = [1, 3]", "levels = \"all\"")).unwrap();
        assert!(validate(&rf).is_ok());
    }

    /// The disk estimate: points kept per box, components, bytes and outputs.
    #[test]
    fn disk_estimate_counts_points_fields_and_outputs() {
        let o = ObserveSpec { kind: "fields".into(), every: 0.5, keys: [("fields".to_string(), toml::Value::Array(vec!["alpha".into(), "beta".into()])), ("stride".to_string(), toml::Value::Integer(2))].into_iter().collect() };
        let spec = FieldsSpec::parse(&o, 2, false).unwrap();
        let (bytes, n) = disk_estimate(&spec, &[(0, 33), (1, 33), (1, 17)], 0.5, 10.0);
        assert_eq!(n, 21);
        assert_eq!(bytes, 8.0 * 4.0 * (17f64.powi(3) * 2.0 + 9f64.powi(3)));
        let mut plane = o.clone();
        plane.keys.insert("plane".into(), "xy".into());
        let (bytes, _) = disk_estimate(&FieldsSpec::parse(&plane, 2, false).unwrap(), &[(0, 33), (1, 33), (1, 17)], 0.5, 10.0);
        assert_eq!(bytes, 8.0 * 4.0 * (17f64.powi(2) * 2.0 + 9f64.powi(2)));
    }
}

#[cfg(test)]
#[path = "fields_output_matter_tests.rs"]
mod matter_tests;
