//! The `fields` observer of a cosmological run: the density contrast, the gravitational waves and the
//! gauge quantities on the periodic box or on a plane of it, as XDMF + HDF5 files for visualisations
//! ([`crate::analysis::fields_output`], whose files, keys and plane it shares).
//!
//! The density contrast is δ = ρ/⟨ρ⟩_V − 1, ρ the fluid's rest-frame energy density and ⟨ρ⟩_V its proper-volume
//! average ([`gw::volume_measures`]). The wave is h^TT_ij, the transverse-traceless part of the metric perturbation
//! q_ij = γ_ij/a_V² − δ_ij whose rate the spectrum measures (arXiv:2612.13329, SM Eqs. S24–S28): q̂_ij(k) projected
//! with Λ_ij,lm = P_il P_jm − ½P_ij P_lm, P_ij = δ_ij − k_L,i k_L,j/k_L², k_L the fourth-order lattice momentum of
//! [`gw::lattice_momentum`], and transformed back. The projection is global: it takes the whole box also when a plane
//! is written. At second order in ζ the induced waves are mixed with the scalar perturbations' gauge-dependent tensor
//! part; the picture is of this slicing, as Ω_GW of the spectrum is.

use super::run::CosmoSystem;
use super::{gw, CosmoEvolver, COSMO_FIELDS};
use crate::analysis::fields_output::{Block, FieldsObserver, FieldsSpec};
use crate::run::runfile::{ObserveSpec, RunFile};
use crate::run::{ObserveCx, Observer, SystemView};
use crate::spacetime::z4c::{sym6, Z_ALPHA, Z_CHI, Z_GT, Z_KHAT, Z_THETA};
use rayon::prelude::*;
use rustfft::num_complex::Complex64;
use std::f64::consts::PI;
use std::path::Path;

/// The fields of a cosmological run (one value per point each).
pub const FIELDS: [&str; 11] = ["delta", "hTT_xx", "hTT_xy", "hTT_xz", "hTT_yy", "hTT_yz", "hTT_zz", "rho", "alpha", "chi", "K"];
/// What is written without the key `fields`.
pub const DEFAULT: [&str; 2] = ["delta", "hTT_xy"];

/// The keys of a `fields` observer of a cosmological run.
pub fn parse(o: &ObserveSpec) -> Result<FieldsSpec, String> {
    FieldsSpec::parse_with(o, 1, &DEFAULT, &|f| {
        if FIELDS.contains(&f) {
            Ok(())
        } else {
            Err(format!("fields observer: unknown field '{f}' of a cosmological run (one of {})", FIELDS.join(", ")))
        }
    })
}

/// The components `which` (of xx, xy, xz, yy, yz, zz) of h^TT_ij at every point, with the measures of the slice.
pub fn tt_strain(ev: &CosmoEvolver, which: &[usize], m: &gw::VolumeMeasures) -> Vec<Vec<f64>> {
    let n = ev.grid.dims()[0];
    let (h, length) = (ev.grid.h(), ev.grid.h() * n as f64);
    let d = ev.grid.raw();
    let q: Vec<Vec<Complex64>> = (0..6)
        .map(|c| {
            let delta = if [0, 3, 5].contains(&c) { 1.0 } else { 0.0 };
            let mut a: Vec<Complex64> = d.par_chunks(COSMO_FIELDS).map(|u| Complex64::new(u[Z_GT + c] / u[Z_CHI] / (m.a_v * m.a_v) - delta, 0.0)).collect();
            super::random_field::fft3(&mut a, n, false);
            a
        })
        .collect();
    let kl: Vec<f64> = (0..n).map(|i| gw::lattice_momentum(2.0 * PI / length * super::random_field::signed(i, n) as f64, h)).collect();
    let norm = 1.0 / (n * n * n) as f64;
    which
        .iter()
        .map(|&c| {
            let mut a: Vec<Complex64> = (0..n * n * n)
                .into_par_iter()
                .map(|p| {
                    let k = [kl[p / (n * n)], kl[(p / n) % n], kl[p % n]];
                    let qh: [Complex64; 6] = std::array::from_fn(|c| q[c][p]);
                    tt_component(&qh, k, c) * norm
                })
                .collect();
            super::random_field::fft3(&mut a, n, true);
            a.into_iter().map(|z| z.re).collect()
        })
        .collect()
}

/// Component `c` (of xx, xy, xz, yy, yz, zz) of Λ_ij,lm q̂_lm for the lattice momentum `kl`, as [`gw::tt_power`]
/// projects (zero where k_L = 0: the mean and the modes at the Nyquist frequency on every axis).
fn tt_component(qh: &[Complex64; 6], kl: [f64; 3], c: usize) -> Complex64 {
    let zero = Complex64::new(0.0, 0.0);
    let k2 = kl[0] * kl[0] + kl[1] * kl[1] + kl[2] * kl[2];
    if k2 == 0.0 {
        return zero;
    }
    let p = |i: usize, j: usize| (if i == j { 1.0 } else { 0.0 }) - kl[i] * kl[j] / k2;
    let (i, j) = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)][c];
    let (mut s, mut tr) = (zero, zero);
    for l in 0..3 {
        for m in 0..3 {
            let v = qh[sym6(l, m)];
            s += p(i, l) * v * p(m, j);
            tr += p(l, m) * v;
        }
    }
    s - 0.5 * p(i, j) * tr
}

/// The observer of a run: the shared writer, and the sampling of the periodic box.
pub struct Fields {
    writer: FieldsObserver,
    t_end: f64,
}

impl Fields {
    pub fn new(o: &ObserveSpec, series: &str, run_name: &str, out_dir: &Path, rf: &RunFile) -> Result<Self, String> {
        // the default plane passes through the box's centre point, (n/2)Δx on each axis (as the bump's centre)
        let centre = (rf.grid.points / 2) as f64 * rf.grid.spacing;
        Ok(Self { writer: FieldsObserver::with_spec(parse(o)?, series, run_name, out_dir, [centre; 3]), t_end: rf.evolution.t_end })
    }

    pub fn declare(&self, out: &mut crate::run::output::RunOutput) {
        self.writer.declare(out);
    }

    fn block(&self, ev: &CosmoEvolver) -> Result<Block, String> {
        let spec = &self.writer.spec;
        let (g, n) = (&ev.grid, ev.grid.dims()[0]);
        let mut idx: [Vec<usize>; 3] = std::array::from_fn(|_| (0..n).step_by(spec.stride).collect());
        if let Some((a, at)) = spec.plane {
            // the box is periodic: the nearest layer of points, or its image
            let k = (at.unwrap_or(self.writer.centre[a]) / g.h()).round();
            idx[a] = vec![(k as i64).rem_euclid(n as i64) as usize];
        }
        let m = gw::volume_measures(ev);
        let prims = spec.fields.iter().any(|f| f == "rho" || f == "delta").then(|| ev.primitives());
        let tt: Vec<usize> = spec.fields.iter().filter_map(|f| component(f)).collect();
        let strain = if tt.is_empty() { Vec::new() } else { tt_strain(ev, &tt, &m) };
        let d = g.raw();
        let data = spec
            .fields
            .iter()
            .map(|f| {
                let value = |p: usize| {
                    let u = &d[p * COSMO_FIELDS..(p + 1) * COSMO_FIELDS];
                    match f.as_str() {
                        "delta" => prims.as_ref().expect("computed above")[p][0] / m.rho_v - 1.0,
                        "rho" => prims.as_ref().expect("computed above")[p][0],
                        "alpha" => u[Z_ALPHA],
                        "chi" => u[Z_CHI],
                        "K" => u[Z_KHAT] + 2.0 * u[Z_THETA],
                        _ => strain[tt.iter().position(|&c| Some(c) == component(f)).expect("a component of the wave")][p],
                    }
                };
                // z slowest, x fastest, as every `fields` file
                let mut v = Vec::with_capacity(idx[0].len() * idx[1].len() * idx[2].len());
                for &iz in &idx[2] {
                    for &iy in &idx[1] {
                        v.extend(idx[0].iter().map(|&ix| value((ix * n + iy) * n + iz)));
                    }
                }
                (f.clone(), v)
            })
            .collect();
        Ok(Block { level: 0, index: 0, x0: std::array::from_fn(|a| g.coord(idx[a][0])), dx: g.h() * spec.stride as f64, dims: std::array::from_fn(|a| idx[a].len()), data })
    }
}

/// The component of h^TT a field name stands for.
fn component(f: &str) -> Option<usize> {
    f.strip_prefix("hTT_").and_then(|c| ["xx", "xy", "xz", "yy", "yz", "zz"].iter().position(|s| *s == c))
}

impl Observer for Fields {
    fn observe(&mut self, cx: &mut ObserveCx) -> crate::Result<Option<Vec<f64>>> {
        let sys: &CosmoSystem = match cx.view {
            SystemView::Cosmology(c) => c,
            _ => return Err("observes cosmological runs only".into()),
        };
        let block = self.block(&sys.ev)?;
        self.writer.write(cx.out, cx.t, &[block])?;
        Ok(None)
    }
    fn at_step(&mut self, next: &mut f64, every: f64, cx: &mut ObserveCx) -> crate::Result<bool> {
        let t_end = self.t_end;
        super::run::at_step_or_end(self, t_end, next, every, cx).map_err(Into::into)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::run::output::RunOutput;
    use crate::run::runner::{run, run_with, RunOptions};

    /// A transverse-traceless lattice wave on an oblique wave vector, with a longitudinal and a trace wave on top: h^TT
    /// is the first alone, at every point and in every component, to round-off.
    #[test]
    fn the_projection_keeps_the_wave_and_drops_the_rest() {
        let n = 12;
        let gauge = super::super::CosmoGauge { h0: 5.0, mu_l: 4.0 };
        let mut ev = super::super::initial::build(n, 2.0 * PI, None, super::super::cosmo_params(crate::spacetime::z4c::Formulation::Bssn, 0.0, 0.0), 0.0, gauge);
        let h = ev.grid.h();
        let mode = [1.0, -2.0, 3.0f64];
        let kl = mode.map(|k| gw::lattice_momentum(k, h));
        // two unit vectors normal to k_L
        let unit = |v: [f64; 3]| {
            let s = v.iter().map(|x| x * x).sum::<f64>().sqrt();
            v.map(|x| x / s)
        };
        let cross = |a: [f64; 3], b: [f64; 3]| [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
        let e1 = unit(cross(kl, [1.0, 0.0, 0.0]));
        let e2 = unit(cross(kl, e1));
        let pairs = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)];
        let wave = |p: usize| {
            let x = [p / (n * n), (p / n) % n, p % n].map(|i| i as f64 * h);
            let phase: f64 = (0..3).map(|a| mode[a] * x[a]).sum();
            pairs.map(|(i, j)| 1e-3 * ((e1[i] * e1[j] - e2[i] * e2[j]) * phase.cos() + 0.7 * (e1[i] * e2[j] + e2[i] * e1[j]) * phase.sin()))
        };
        let d = ev.grid.raw_mut();
        for p in 0..n * n * n {
            let phase: f64 = [p / (n * n), (p / n) % n, p % n].iter().zip(mode).map(|(i, m)| *i as f64 * h * m).sum();
            let w = wave(p);
            d[p * COSMO_FIELDS + Z_CHI] = 1.0;
            for (c, (i, j)) in pairs.into_iter().enumerate() {
                let delta = if i == j { 1.0 } else { 0.0 };
                d[p * COSMO_FIELDS + Z_GT + c] = delta * (1.0 + 2e-3 * phase.sin()) + w[c] + 3e-3 * kl[i] * kl[j] * phase.cos();
            }
        }
        let m = gw::volume_measures(&ev);
        let tt = tt_strain(&ev, &[0, 1, 2, 3, 4, 5], &m);
        let worst = (0..n * n * n).flat_map(|p| (0..6).map(move |c| (p, c))).map(|(p, c)| (tt[c][p] - wave(p)[c] / (m.a_v * m.a_v)).abs()).fold(0.0, f64::max);
        println!("h^TT of an oblique lattice wave of 1e-3 beside longitudinal and trace waves: largest error {worst:.1e}");
        assert!(worst < 1e-15, "{worst:e}");
    }

    const RUN: &str = "format = 4\ndefaults = \"0.16\"\nsystem = \"cosmology\"\n[grid]\npoints = 10\nspacing = 0.6283185307179586\n[boundary]\nkind = \"periodic\"\n[initial_data]\nkind = \"curvature_perturbation\"\na_zeta = 1e-3\nsigma = 0.3\nk_star = 1.0\nh0 = 5.0\nseed = 4\n[evolution]\nt_end = 0.4\ndissipation = 0.0\nformulation = \"bssn\"\n[[observe]]\nkind = \"gw_spectrum\"\nevery = 0.1\n[[observe]]\nkind = \"flrw\"\nevery = 0.05\n";

    /// Field output changes nothing else of a run (every series computationally equivalent, identical to the last bit,
    /// the checkpoint's state too as the run goes on from it), a stopped and resumed run writes the same files byte for
    /// byte, the plane is the volume's layer, and the values are those of the state: δ averages to zero over the proper
    /// volume.
    #[test]
    fn output_changes_nothing_and_resumes() {
        let dir = std::env::temp_dir().join(format!("nr_cosmo_fields_{}", std::process::id()));
        let all = FIELDS.map(|f| format!("\"{f}\"")).join(", ");
        let text = format!("{RUN}[[observe]]\nkind = \"fields\"\nname = \"fields_plane\"\nevery = 0.1\nplane = \"xz\"\n[[observe]]\nkind = \"fields\"\nname = \"fields_volume\"\nevery = 0.1\nfields = [{all}]\n");
        let parse = |t: &str| crate::run::runfile::parse(t).unwrap();
        run(&parse(RUN), "u", &dir.join("without"), &[], |_| {}).unwrap();
        run(&parse(&text), "u", &dir.join("with"), &[], |_| {}).unwrap();
        run_with(&parse(&text), "u", &dir.join("resumed"), &[], &RunOptions::default().checkpoint_minutes(1e9).stop_after_steps(Some(40)), |_| {}).unwrap();
        run(&parse(&text), "u", &dir.join("resumed"), &[], |_| {}).unwrap();
        let read = |d: &str| RunOutput::read(&dir.join(d).join("u.h5")).unwrap();
        let (a, b, c) = (read("without"), read("with"), read("resumed"));
        for (name, s) in a.all_series() {
            assert_eq!(Some(s), b.series(name), "series {name}");
        }
        for (name, s) in b.all_series() {
            assert_eq!(Some(s), c.series(name), "series {name}, resumed");
        }
        let series: Vec<&str> = b.all_series().map(|(n, _)| n).filter(|n| n.starts_with("fields") && !n.ends_with("_blocks")).collect();
        assert_eq!(series.len(), 2);
        let outputs = b.series(series[0]).unwrap().rows.len();
        assert!(outputs >= 3);
        let mut files = 0;
        for s in &series {
            let mut names: Vec<String> = (0..outputs).map(|k| format!("u_{s}/{k:06}.h5")).collect();
            names.push(format!("u_{s}.xmf"));
            for f in names {
                assert_eq!(std::fs::read(dir.join("with").join(&f)).unwrap(), std::fs::read(dir.join("resumed").join(&f)).unwrap(), "{f}");
                files += 1;
            }
        }
        // the last output against the state, evolved here
        let data = |s: &str, f: &str| -> Vec<f64> {
            let file = hdf5_pure::File::open(dir.join("with").join(format!("u_{s}/{:06}.h5", outputs - 1))).unwrap();
            file.dataset(&format!("level1_box1/{f}")).unwrap().read_f64().unwrap()
        };
        let n = 10;
        let (plane, volume) = (data(series[0], "hTT_xy"), data(series[1], "hTT_xy"));
        for iz in 0..n {
            for ix in 0..n {
                assert_eq!(plane[iz * n + ix], volume[(iz * n + n / 2) * n + ix]);
            }
        }
        let (delta, rho, chi) = (data(series[1], "delta"), data(series[1], "rho"), data(series[1], "chi"));
        let vol: f64 = chi.iter().map(|c| c.powf(-1.5)).sum();
        let mean = delta.iter().zip(&chi).map(|(d, c)| d * c.powf(-1.5)).sum::<f64>() / vol;
        let size = delta.iter().fold(0.0f64, |m, d| m.max(d.abs()));
        let rho_v = b.series("flrw").unwrap().rows.last().unwrap()[4];
        assert!(mean.abs() < 1e-12 && size > 1e-3 && delta.iter().zip(&rho).all(|(d, r)| (r / rho_v - 1.0 - d).abs() < 1e-14), "{mean:e} {size:e}");
        let trace = (0..n * n * n).map(|p| ["hTT_xx", "hTT_yy", "hTT_zz"].iter().map(|f| data(series[1], f)[p]).sum::<f64>().abs()).fold(0.0, f64::max);
        let wave = volume.iter().fold(0.0f64, |m, d| m.max(d.abs()));
        println!("field output of a cosmological run: the other {} series unchanged, {files} files equal after stop and resume; largest |δ| {size:.2e}, |h_xy^TT| {wave:.2e}, trace {trace:.1e}", a.all_series().count());
        assert!(wave > 0.0 && trace < 1e-10 * wave, "{wave:e} {trace:e}");
        // refused: a field of another system, a second level
        for (from, to) in [("plane = \"xz\"", "fields = [\"psi4_re\"]"), ("plane = \"xz\"", "levels = [2]")] {
            assert!(crate::run::runfile::parse(&text.replace(from, to)).is_err());
        }
        crate::run::runner::validate(&parse(&text)).unwrap();
        println!("{}", crate::run::runner::describe(&parse(&text)));
        std::fs::remove_dir_all(&dir).ok();
    }
}
