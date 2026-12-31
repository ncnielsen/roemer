//! The shape of a hole at rest, read off a run's fields: the measure of check 7 of `verification/new-checks-0.16b` (Hannam et al. 2008,
//! arXiv:0804.0628). For `roemer/tests/release_regression.rs` and the tests of `../stationary_trumpet.rs`.
use roemer_core::run::output::RunOutput;
use std::path::Path;

/// The coefficients of the least-squares fit of y by the given columns (normal equations, Gaussian elimination with pivots).
pub fn least_squares(columns: &[Vec<f64>], y: &[f64]) -> Option<Vec<f64>> {
    let n = columns.len();
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(a, b)| a * b).sum::<f64>();
    let mut m: Vec<Vec<f64>> = columns.iter().map(|a| columns.iter().map(|b| dot(a, b)).chain([dot(a, y)]).collect()).collect();
    for i in 0..n {
        let p = (i..n).max_by(|&a, &b| m[a][i].abs().total_cmp(&m[b][i].abs()))?;
        m.swap(i, p);
        if m[i][i] == 0.0 || !m[i][i].is_finite() {
            return None;
        }
        let pivot = m[i].clone();
        for row in m.iter_mut().skip(i + 1) {
            let factor = row[i] / pivot[i];
            (i..=n).for_each(|k| row[k] -= factor * pivot[k]);
        }
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        x[i] = (m[i][n] - (i + 1..n).map(|k| m[i][k] * x[k]).sum::<f64>()) / m[i][i];
    }
    Some(x)
}

/// A hole that has settled in the moving-puncture gauge, as check 7 of `verification/new-checks-0.16b/judge.py` measures it: the areal radius where the
/// lapse is zero, and lapse and K where the areal radius is 2 (mass 1). Each is a cubic fitted to the points of the plane near that place.
pub struct Shape {
    pub throat: f64,
    pub lapse: f64,
    pub curvature: f64,
}

/// What `Shape` reads of a point: its distance from the hole, areal radius, lapse and K.
pub struct PlanePoint {
    pub r: f64,
    pub areal: f64,
    pub lapse: f64,
    pub curvature: f64,
}

impl PlanePoint {
    /// From the place relative to the hole, lapse, χ, K and γ̃ (xx, xy, xz, yy, yz, zz); None where they give no areal radius.
    pub fn new(x: [f64; 3], lapse: f64, chi: f64, curvature: f64, g: [f64; 6]) -> Option<Self> {
        let r = x.iter().map(|v| v * v).sum::<f64>().sqrt();
        let n = x.map(|v| v / r);
        let radial = g[0] * n[0] * n[0] + g[3] * n[1] * n[1] + g[5] * n[2] * n[2] + 2.0 * (g[1] * n[0] * n[1] + g[2] * n[0] * n[2] + g[4] * n[1] * n[2]);
        let across = 0.5 * (g[0] + g[3] + g[5] - radial);
        (chi > 0.0 && across > 0.0).then(|| Self { r, areal: r * (across / chi).sqrt(), lapse, curvature })
    }
}

impl Shape {
    pub fn from_points(points: &[PlanePoint]) -> Result<Self, String> {
        let at_zero = |points: &[(f64, f64)], least: usize, place: &str| {
            if points.len() < least {
                return Err(format!("only {} points {place}", points.len()));
            }
            let columns: Vec<Vec<f64>> = (0..4).map(|k| points.iter().map(|p| p.0.powi(k)).collect()).collect();
            least_squares(&columns, &points.iter().map(|p| p.1).collect::<Vec<_>>()).map(|c| c[0]).ok_or(format!("no fit {place}"))
        };
        let near = |value: fn(&PlanePoint) -> f64| -> Vec<(f64, f64)> { points.iter().filter(|p| (p.areal - 2.0).abs() < 0.15 && p.r > 0.4).map(|p| (p.areal - 2.0, value(p))).collect() };
        let inside: Vec<(f64, f64)> = points.iter().filter(|p| p.lapse > 0.05 && p.lapse < 0.30 && p.r < 1.0).map(|p| (p.lapse, p.areal)).collect();
        Ok(Self { throat: at_zero(&inside, 20, "inside the horizon")?, lapse: at_zero(&near(|p| p.lapse), 40, "near the horizon")?, curvature: at_zero(&near(|p| p.curvature), 40, "near the horizon")? })
    }

    /// From that output of the observer `fields` of the run `h5` (a plane; its finest box), with the hole at that place.
    pub fn of(o: &RunOutput, h5: &Path, output: usize, hole: [f64; 3]) -> Result<Self, String> {
        let blocks = o.series("fields_blocks").ok_or("no series 'fields_blocks'")?;
        let of = |b: &[f64], c: &str| blocks.columns.iter().position(|x| x == c).map(|k| b[k]).ok_or(format!("fields_blocks has no {c}"));
        let level = blocks.columns.iter().position(|x| x == "level").ok_or("fields_blocks has no level")?;
        let finest = blocks.rows.iter().filter(|b| of(b, "output") == Ok(output as f64)).max_by(|a, b| a[level].total_cmp(&b[level]));
        let b = finest.ok_or(format!("no box in output {output}"))?;
        let name = h5.file_stem().and_then(|s| s.to_str()).ok_or("no file name")?;
        let path = h5.with_file_name(format!("{name}_fields")).join(format!("{output:06}.h5"));
        let file = hdf5_pure::File::open(&path).map_err(|e| format!("{}: {e}", path.display()))?;
        let group = format!("level{}_box{}", of(b, "level")?, of(b, "box")?);
        let read = |f: &str| file.dataset(&format!("{group}/{f}")).and_then(|d| d.read_f64()).map_err(|e| format!("{}: {group}/{f}: {e}", path.display()));
        let (lapse, chi, k) = (read("alpha")?, read("chi")?, read("K")?);
        let g = ["gt_xx", "gt_xy", "gt_xz", "gt_yy", "gt_yz", "gt_zz"].iter().map(|f| read(f)).collect::<Result<Vec<_>, _>>()?;
        let (nx, ny, h) = (of(b, "nx")? as usize, of(b, "ny")? as usize, of(b, "dx")?);
        let corner = [of(b, "x0")?, of(b, "y0")?, of(b, "z0")?];
        let points: Vec<PlanePoint> = (0..lapse.len())
            .filter_map(|q| {
                let i = [q % nx, (q / nx) % ny, q / (nx * ny)];
                let x = std::array::from_fn(|a| corner[a] + i[a] as f64 * h - hole[a]);
                PlanePoint::new(x, lapse[q], chi[q], k[q], std::array::from_fn(|c| g[c][q]))
            })
            .collect();
        Self::from_points(&points)
    }
}
