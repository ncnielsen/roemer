//! Saved states for tracing two codes side by side (`verification/side-by-side/trace/README.md` says what a state file holds).
//!
//!     trace_state evolve FOLDER case=wave|box|wave2|box2 [t_end=] [every=STEPS] [trace_free=1] [dissipation=] [noise=] [plant=...]
//!     trace_state evolve FOLDER from=STATE dt= [...]
//!     trace_state rates STATE FOLDER [dissipation=] [kappa1=] ... [plant=term:... or edge:...]
//!     trace_state self-test FOLDER
//!
//! `evolve` writes the states of a small vacuum run, with one planted difference if asked for:
//! `plant=term:NAME:FACTOR` (FACTOR times that term is added to every rate), `plant=parts:NAME:X:...` (settings changed, see `PARTS`), `plant=edge:RATE` (added to the lapse's rate in the three
//! outer layers) or `plant=value:STEP:POINT:FIELD:CHANGE` (added to one value after that step).
//! `rates` reads any state in this form, from whatever code, and writes the rate of change of every field that Roemer gives it: `rates.state`, and one file for
//! each term. The terms are found from outside, by setting inputs of the solver's own right-hand side to zero one group after the other; their sum
//! is the rate. The settings come from the state's header; those on the command line replace them.
use numerical_relativity::spacetime::testbeds::Testbed;
use numerical_relativity::spacetime::z4c::{
    DriverCoefficient, Formulation, Gauge, Lapse, RicciGamma, Shift, Z_ALPHA, Z_AT, Z_BETA, Z_CHI,
    Z_GAM, Z_GT, Z_KHAT, Z_THETA, Z4C_FIELDS as F, Z4cDerivs, Z4cMatter, Z4cParams, advect_upwind4,
    z4c_rhs,
};
use numerical_relativity::spacetime::z4c::{det, inverse, sym6};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use std::collections::BTreeMap;
use std::io::{Read, Write};
use std::path::Path;

const NAMES: [&str; F] = [
    "chi", "gt_xx", "gt_xy", "gt_xz", "gt_yy", "gt_yz", "gt_zz", "K_hat", "At_xx", "At_xy",
    "At_xz", "At_yy", "At_yz", "At_zz", "Theta", "Gamt_x", "Gamt_y", "Gamt_z", "alpha", "beta_x",
    "beta_y", "beta_z",
];
const TERMS: [&str; 10] = [
    "dissipation",
    "damping",
    "advection",
    "lapse_derivatives",
    "shift_derivatives",
    "gradient_K",
    "metric_second",
    "metric_first",
    "no_derivatives",
    "outer_boundary",
];
/// Parts of the evolution that a setting can change ([`Plant::Parts`]), each by its own number, 0 for no change.
const PARTS: [&str; 10] = [
    "dissipation",       // times 1 + x
    "eta",               // the damping of the shift, times 1 + x
    "shift_source",      // the coefficient of the evolved Gamma in the shift's rate, times 1 + x
    "shift_lapse_power", // that coefficient times lapse^x
    "lapse_source",      // the coefficient 2 of 1 + log slicing, times 1 + x
    "lapse_power",       // d alpha/dt = -2 alpha^(1 + x) K
    "lapse_advection",   // the advection of the lapse, times 1 + x
    "shift_advection",   // the advection of the shift, times 1 + x
    "rk3",               // x = 1: Kutta's method of third order in the place of the fourth
    "rk2",               // x = 1: the midpoint method of second order
];
/// Layers of points at a radiative face that follow the boundary condition.
const BAND: usize = 3;
type Failure = Box<dyn std::error::Error>;
type Settings = BTreeMap<String, String>;

fn stop<T>(why: impl Into<String>) -> Result<T, Failure> {
    Err(why.into().into())
}

const SETTINGS: [&str; 9] = [
    "formulation",
    "kappa1",
    "kappa2",
    "dissipation",
    "lapse",
    "shift",
    "eta",
    "shift_coefficient",
    "ricci_gamma",
];

/// The solver's settings from their names.
fn parameters(s: &Settings) -> Result<(Z4cParams, f64), Failure> {
    if let Some(k) = s.keys().find(|k| !SETTINGS.contains(&k.as_str())) {
        return stop(format!("no setting {k}; there are {}", SETTINGS.join(", ")));
    }
    let text = |k: &str, d: &str| s.get(k).cloned().unwrap_or(d.to_string());
    let number = |k: &str| -> Result<f64, Failure> {
        s.get(k)
            .ok_or(format!("the setting {k} is missing (give {k}=...)"))?
            .parse::<f64>()
            .map_err(|e| format!("{k}: {e}").into())
    };
    let formulation = Formulation::parse(&text("formulation", "z4c")).ok_or("formulation")?;
    let lapse = Lapse::parse(&text("lapse", "1+log")).ok_or("lapse: 1+log, harmonic or frozen")?;
    let shift = match text("shift", "gamma-driver").as_str() {
        "gamma-driver" => Shift::GammaDriver {
            eta: number("eta")?,
            coefficient: match text("shift_coefficient", "3/4").as_str() {
                "3/4" => DriverCoefficient::ThreeQuarters,
                "1" => DriverCoefficient::One,
                c => return stop(format!("shift_coefficient {c}: 3/4 or 1")),
            },
        },
        "harmonic" => Shift::Harmonic,
        "frozen" => Shift::Frozen,
        c => return stop(format!("shift {c}: gamma-driver, harmonic or frozen")),
    };
    let ricci = RicciGamma::parse(&text("ricci_gamma", "evolved")).ok_or("ricci_gamma")?;
    let p = Z4cParams::default()
        .with_formulation(formulation)
        .with_damping(number("kappa1")?, number("kappa2")?)
        .with_gauge(Gauge { lapse, shift })
        .with_ricci_gamma(ricci);
    Ok((p, number("dissipation")?))
}

// --- the file ---------------------------------------------------------------------------------------------------
/// Write one file: a line with the form's name, the header's length in bytes, the header (TOML), the numbers.
#[allow(clippy::too_many_arguments)]
fn write(
    path: &Path,
    kind: &str,
    term: Option<&str>,
    t: f64,
    g: &Z4cGrid,
    values: &[f64],
    s: &Settings,
    ledger: &[(&str, f64)],
) -> Result<(), Failure> {
    let [nx, ny, nz] = g.dims();
    let x = g.point(0, 0, 0);
    let boundary = if g.boundary() == Z4cBoundary::Periodic {
        "periodic"
    } else {
        "radiative"
    };
    let mut h = format!(
        "kind = \"{kind}\"\ncode = \"Roemer\"\nversion = \"{}\"\ntime = {t:?}\nunits = \"G = c = 1\"\npoints = [{nx}, {ny}, {nz}]\nspacing = [{h:?}, {h:?}, {h:?}]\nfirst = [{:?}, {:?}, {:?}]\nboundary = \"{boundary}\"\nboundary_layers = {}\nfields = {NAMES:?}\n",
        env!("CARGO_PKG_VERSION"),
        x[0],
        x[1],
        x[2],
        if boundary == "periodic" { 0 } else { BAND },
        h = g.h()
    );
    if let Some(term) = term {
        h += &format!("term = \"{term}\"\n");
    }
    h += "[settings]\n";
    s.iter().for_each(|(k, v)| h += &format!("{k} = {v:?}\n"));
    if !ledger.is_empty() {
        h += "[ledger]\n";
        ledger.iter().for_each(|(k, v)| {
            h += &if v.is_finite() {
                format!("{k} = {v:?}\n")
            } else {
                format!("{k} = nan\n")
            }
        });
    }
    let mut out = format!("trace-state 1\n{}\n{h}", h.len()).into_bytes();
    out.reserve(8 * values.len());
    values
        .iter()
        .for_each(|v| out.extend_from_slice(&v.to_le_bytes()));
    std::fs::File::create(path)?.write_all(&out)?;
    Ok(())
}

/// A state of any code in this form as a grid of the solver.
fn read(path: &Path) -> Result<(Z4cGrid, f64, Settings), Failure> {
    let mut bytes = Vec::new();
    std::fs::File::open(path)
        .map_err(|e| format!("{}: {e}", path.display()))?
        .read_to_end(&mut bytes)?;
    let mut lines = bytes.splitn(3, |b| *b == b'\n');
    let (Some(b"trace-state 1"), Some(length), Some(rest)) =
        (lines.next(), lines.next(), lines.next())
    else {
        return stop(format!("{}: not a trace-state 1 file", path.display()));
    };
    let length: usize = std::str::from_utf8(length)?.parse()?;
    if length > rest.len() {
        return stop("the header is cut off");
    }
    let head: toml::Table = std::str::from_utf8(&rest[..length])?.parse()?;
    let word = |k: &str| {
        head.get(k)
            .and_then(|v| v.as_str())
            .ok_or(format!("{k} is missing"))
    };
    let list = |k: &str| {
        head.get(k)
            .and_then(|v| v.as_array())
            .ok_or(format!("{k} is missing"))
    };
    let numbers = |k: &str| -> Result<Vec<f64>, Failure> {
        Ok(list(k)?
            .iter()
            .filter_map(|v| v.as_float().or(v.as_integer().map(|i| i as f64)))
            .collect())
    };
    if word("kind")? != "state" || word("units")? != "G = c = 1" {
        return stop("needs kind = \"state\" and units = \"G = c = 1\"");
    }
    let points: Vec<usize> = numbers("points")?.iter().map(|v| *v as usize).collect();
    let (spacing, first) = (numbers("spacing")?, numbers("first")?);
    if points.len() != 3
        || spacing.len() != 3
        || first.len() != 3
        || spacing.iter().any(|h| (h / spacing[0] - 1.0).abs() > 1e-12)
    {
        return stop("the solver needs three axes with the same spacing");
    }
    let fields: Vec<&str> = list("fields")?.iter().filter_map(|v| v.as_str()).collect();
    let values: Vec<f64> = rest[length..]
        .chunks_exact(8)
        .map(|c| f64::from_le_bytes(c.try_into().unwrap()))
        .collect();
    let n = points[0] * points[1] * points[2];
    if values.len() != n * fields.len() || !(rest.len() - length).is_multiple_of(8) {
        return stop(format!(
            "{} numbers, but {} points of {} fields",
            values.len(),
            n,
            fields.len()
        ));
    }
    let mut g = match word("boundary")? {
        "periodic" => Z4cGrid::new_box([points[0], points[1], points[2]], spacing[0]),
        b @ ("radiative" | "none") => {
            if points.iter().any(|p| *p != points[0]) || points[0] <= 2 * BAND {
                return stop(
                    "a grid that is not periodic must be a cube of more than 6 points a side",
                );
            }
            let mut g = Z4cGrid::new(points[0], spacing[0], Z4cBoundary::Sommerfeld);
            if b == "none" {
                g.set_prescribed_boundary(true); // the outer layers have no rate
            } else if (0..3).any(|a| (first[a] - g.point(0, 0, 0)[a]).abs() > 1e-9 * spacing[0]) {
                return stop(
                    "the radiative condition is about the middle of the grid: x = 0 must be there; with boundary = \"none\" the outer layers are left out",
                );
            }
            g
        }
        b => return stop(format!("boundary {b}: periodic, radiative or none")),
    };
    // a field that the other code does not have is told, and is zero (Theta of BSSN); any other must be there
    for (f, name) in NAMES.iter().enumerate() {
        match fields.iter().position(|x| x == name) {
            Some(q) => (0..n).for_each(|p| g.raw_mut()[p * F + f] = values[p * fields.len() + q]),
            None if *name == "Theta" => eprintln!("the state has no Theta: taken as 0"),
            None => return stop(format!("the state has no field {name}")),
        }
    }
    let settings = head
        .get("settings")
        .and_then(|s| s.as_table())
        .map(|t| {
            t.iter()
                .map(|(k, v)| {
                    (
                        k.clone(),
                        v.as_str().map_or(v.to_string(), |s| s.to_string()),
                    )
                })
                .collect()
        })
        .unwrap_or_default();
    let time = head
        .get("time")
        .and_then(|t| t.as_float().or(t.as_integer().map(|i| i as f64)))
        .ok_or("time is missing")?;
    Ok((g, time, settings))
}

/// Sums over the grid that say where a loss came from.
fn ledger(g: &Z4cGrid) -> Vec<(&'static str, f64)> {
    let n = g.raw().len() / F;
    let row = |p: usize| &g.raw()[p * F..(p + 1) * F];
    let mean = |f: &dyn Fn(&[f64]) -> f64| (0..n).map(|p| f(row(p))).sum::<f64>() / n as f64;
    let (h, m) = if g.boundary() == Z4cBoundary::Periodic {
        let c = g.periodic_constraints();
        (c.hamiltonian_l2, c.momentum_l2)
    } else {
        let c = g.constraints(g.h() * ((g.n() - 1) as f64 / 2.0 - BAND as f64 - 1.0));
        (c.hamiltonian_rms, c.momentum_rms)
    };
    let six = |r: &[f64], o: usize| -> [f64; 6] { r[o..o + 6].try_into().unwrap() };
    let trace = |r: &[f64]| {
        let i = inverse(&six(r, Z_GT));
        (0..3)
            .flat_map(|a| (0..3).map(move |b| (a, b)))
            .map(|(a, b)| i[sym6(a, b)] * r[Z_AT + sym6(a, b)])
            .sum::<f64>()
    };
    vec![
        ("mean_sqrt_gamma", mean(&|r| r[Z_CHI].powf(-1.5))),
        ("mean_lapse", mean(&|r| r[Z_ALPHA])),
        ("mean_K_hat", mean(&|r| r[Z_KHAT])),
        ("hamiltonian_rms", h),
        ("momentum_rms", m),
        (
            "det_minus_1_rms",
            mean(&|r| (det(&six(r, Z_GT)) - 1.0).powi(2)).sqrt(),
        ),
        ("trace_At_rms", mean(&|r| trace(r).powi(2)).sqrt()),
    ]
}

// --- the terms --------------------------------------------------------------------------------------------------
/// The solver's derivatives at one point, by the same centred differences of fourth order.
fn derivatives(g: &Z4cGrid, q: [usize; 3]) -> (Z4cDerivs, [f64; F]) {
    let (dims, h) = (g.dims(), g.h());
    let at = |o: [isize; 3], f: usize| {
        let w: [usize; 3] =
            std::array::from_fn(|a| (q[a] as isize + o[a]).rem_euclid(dims[a] as isize) as usize); // (the points treated here never reach past an open face)
        g.get(w[0], w[1], w[2], f)
    };
    let along = |a: usize, k: isize, f: usize| {
        let mut o = [0; 3];
        o[a] = k;
        at(o, f)
    };
    let d1 = |a: usize, f: usize| {
        (-along(a, 2, f) + 8.0 * along(a, 1, f) - 8.0 * along(a, -1, f) + along(a, -2, f))
            / (12.0 * h)
    };
    let d2 = |a: usize, b: usize, f: usize| {
        if a == b {
            return (-along(a, 2, f) + 16.0 * along(a, 1, f) - 30.0 * along(a, 0, f)
                + 16.0 * along(a, -1, f)
                - along(a, -2, f))
                / (12.0 * (h * h));
        }
        let w = [(-2isize, 1.0), (-1, -8.0), (1, 8.0), (2, -1.0)];
        let mut s = 0.0;
        for (i, wi) in w {
            for (j, wj) in w {
                let mut o = [0; 3];
                (o[a], o[b]) = (i, j);
                s += wi * wj * at(o, f);
            }
        }
        s / (144.0 * (h * h))
    };
    let mut d = Z4cDerivs::default();
    for k in 0..3 {
        (d.dchi[k], d.dkhat[k], d.dtheta[k], d.dalpha[k]) =
            (d1(k, Z_CHI), d1(k, Z_KHAT), d1(k, Z_THETA), d1(k, Z_ALPHA));
        d.dgt[k] = std::array::from_fn(|c| d1(k, Z_GT + c));
        d.dgam[k] = std::array::from_fn(|i| d1(k, Z_GAM + i));
        d.dbeta[k] = std::array::from_fn(|i| d1(k, Z_BETA + i));
        for l in 0..3 {
            let (a, b) = (k.min(l), k.max(l));
            (d.ddchi[3 * k + l], d.ddalpha[3 * k + l]) = (d2(a, b, Z_CHI), d2(a, b, Z_ALPHA));
            d.ddgt[3 * k + l] = std::array::from_fn(|c| d2(a, b, Z_GT + c));
            d.ddbeta[3 * k + l] = std::array::from_fn(|i| d2(a, b, Z_BETA + i));
        }
    }
    let beta: [f64; 3] = std::array::from_fn(|i| at([0; 3], Z_BETA + i));
    let mut adv = [0.0; F];
    if beta.iter().any(|v| *v != 0.0) {
        adv = std::array::from_fn(|f| {
            (0..3)
                .map(|k| advect_upwind4(|s| along(k, s, f), beta[k], h))
                .sum()
        });
    }
    (d, adv)
}

/// The rates as the solver gives them, and their terms in the order of [`TERMS`]. Each term is what the rates lose when its inputs are set to zero
/// after those of the terms before it. Also the number of values at which the pieces do not start from the solver's own rate, to the last bit.
fn rates_and_terms(
    g: &Z4cGrid,
    p: &Z4cParams,
    dissipation: f64,
) -> (Vec<f64>, Vec<Vec<f64>>, usize) {
    let full = g.rhs(p, dissipation);
    let plain = g.rhs(p, 0.0);
    let [nx, ny, nz] = g.dims();
    let mut terms = vec![vec![0.0; full.len()]; TERMS.len()];
    let undamped = p.with_damping(0.0, 0.0);
    let mut unequal = 0;
    for (i, j, k) in
        (0..nx).flat_map(|i| (0..ny).flat_map(move |j| (0..nz).map(move |k| (i, j, k))))
    {
        let b = g.index(i, j, k);
        let open = g.boundary() != Z4cBoundary::Periodic;
        if open && [i, j, k].iter().any(|v| *v < BAND || *v >= nx - BAND) {
            terms[9][b..b + F].copy_from_slice(&full[b..b + F]);
            continue;
        }
        let u: [f64; F] = g.raw()[b..b + F].try_into().unwrap();
        let (mut d, mut adv) = derivatives(g, [i, j, k]);
        let mut now = z4c_rhs(&u, &d, &adv, &Z4cMatter::default(), p);
        unequal += (0..F)
            .filter(|f| now[*f].to_bits() != plain[b + f].to_bits())
            .count();
        (0..F).for_each(|f| terms[0][b + f] = full[b + f] - plain[b + f]);
        for (q, term) in terms.iter_mut().enumerate().take(8).skip(1) {
            match q {
                1 => {}
                2 => adv = [0.0; F],
                3 => (d.dalpha, d.ddalpha) = ([0.0; 3], [0.0; 9]),
                4 => (d.dbeta, d.ddbeta) = ([[0.0; 3]; 3], [[0.0; 3]; 9]),
                5 => (d.dkhat, d.dtheta) = ([0.0; 3], [0.0; 3]),
                6 => (d.ddchi, d.ddgt, d.dgam) = ([0.0; 9], [[0.0; 6]; 9], [[0.0; 3]; 3]),
                _ => (d.dchi, d.dgt) = ([0.0; 3], [[0.0; 6]; 3]),
            }
            let next = z4c_rhs(&u, &d, &adv, &Z4cMatter::default(), &undamped);
            (0..F).for_each(|f| term[b + f] = now[f] - next[f]);
            now = next;
        }
        terms[8][b..b + F].copy_from_slice(&now);
    }
    (full, terms, unequal)
}

// --- the two small runs -----------------------------------------------------------------------------------------
/// `wave` and `box` are the runs of `PLAN.md`; `wave2` (amplitude=, wavelength=, points=, shifted=0|1) and `box2` (amplitude=, width=, spacing=)
/// those of `PLAN_BLIND.md`. The numbers are taken out of `keys`.
fn case(name: &str, keys: &mut Settings) -> Result<(Z4cGrid, f64, Settings), Failure> {
    let mut number = |k: &str| -> Result<f64, Failure> {
        Ok(keys
            .remove(k)
            .ok_or(format!("case {name} needs {k}="))?
            .parse()?)
    };
    let settings = |list: &[(&str, &str)]| {
        list.iter()
            .map(|(k, v)| (k.to_string(), v.to_string()))
            .collect::<Settings>()
    };
    match name {
        "wave" => {
            let mut g = Z4cGrid::new_box([20, 1, 1], 0.05);
            g.fill_from_adm(|x| Testbed::GaugeWave { amplitude: 0.1 }.exact(x[0], 0.0));
            Ok((
                g,
                0.0125,
                settings(&[
                    ("formulation", "z4c"),
                    ("kappa1", "0.02"),
                    ("kappa2", "0"),
                    ("dissipation", "0.02"),
                    ("lapse", "1+log"),
                    ("shift", "gamma-driver"),
                    ("shift_coefficient", "1"),
                    ("eta", "2"),
                ]),
            ))
        }
        "box" => {
            let mut g = Z4cGrid::new(29, 0.5, Z4cBoundary::Sommerfeld);
            g.fill_from_adm(|x| {
                (
                    [1.0, 0.0, 0.0, 1.0, 0.0, 1.0],
                    [0.0; 6],
                    1.0 + 0.01 * (-(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]) / 4.0).exp(),
                    [0.0; 3],
                )
            });
            Ok((
                g,
                0.125,
                settings(&[
                    ("formulation", "z4c"),
                    ("kappa1", "0.02"),
                    ("kappa2", "0"),
                    ("dissipation", "0.02"),
                    ("lapse", "harmonic"),
                    ("shift", "frozen"),
                ]),
            ))
        }
        "wave2" => {
            let (amplitude, length) = (number("amplitude")?, number("wavelength")?);
            let (points, shifted) = (number("points")? as usize, number("shifted")? != 0.0);
            let h = length / points as f64;
            let test = if shifted {
                Testbed::ShiftedGaugeWave { amplitude }
            } else {
                Testbed::GaugeWave { amplitude }
            };
            let mut g = Z4cGrid::new_box([points, 1, 1], h);
            g.fill_from_adm(|x| {
                // the wave of length 1, stretched: the curvature falls with the length
                let (gamma, k, lapse, shift) = test.exact(x[0] / length, 0.0);
                (gamma, k.map(|v| v / length), lapse, shift)
            });
            Ok((
                g,
                0.25 * h,
                settings(&[
                    ("formulation", "z4c"),
                    ("kappa1", "0.05"),
                    ("kappa2", "0"),
                    ("dissipation", "0.03"),
                    ("lapse", "1+log"),
                    ("shift", "gamma-driver"),
                    ("shift_coefficient", "3/4"),
                    ("eta", "1"),
                ]),
            ))
        }
        "box2" => {
            let (amplitude, width, h) =
                (number("amplitude")?, number("width")?, number("spacing")?);
            let mut g = Z4cGrid::new(29, h, Z4cBoundary::Sommerfeld);
            g.fill_from_adm(|x| {
                let r2 = x.iter().map(|v| v * v).sum::<f64>();
                let lapse = 1.0 + amplitude * (-r2 / (width * width)).exp();
                ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], lapse, [0.0; 3])
            });
            Ok((
                g,
                0.25 * h,
                settings(&[
                    ("formulation", "z4c"),
                    ("kappa1", "0.05"),
                    ("kappa2", "0"),
                    ("dissipation", "0.03"),
                    ("lapse", "harmonic"),
                    ("shift", "frozen"),
                ]),
            ))
        }
        _ => stop(format!("case {name}: wave, box, wave2 or box2")),
    }
}

enum Plant {
    Nothing,
    Term(usize, f64),
    Edge(f64),
    /// The numbers of [`PARTS`], then factors on [`TERMS`]: `parts:eta:0.5:term_damping:0.1`.
    Parts(Vec<f64>),
    Value {
        step: usize,
        point: usize,
        field: usize,
        change: f64,
    },
}

impl Plant {
    fn parse(s: &str) -> Result<Self, Failure> {
        let w: Vec<&str> = s.split(':').collect();
        let place = |list: &[&str], name: &str| {
            list.iter()
                .position(|n| *n == name)
                .ok_or(format!("no such name: {name}"))
        };
        Ok(match w[..] {
            ["parts", ref list @ ..] if list.len() % 2 == 0 => {
                let mut x = vec![0.0; PARTS.len() + TERMS.len()];
                for q in list.chunks_exact(2) {
                    let i = match q[0].strip_prefix("term_") {
                        Some(name) => PARTS.len() + place(&TERMS, name)?,
                        None => place(&PARTS, q[0])?,
                    };
                    x[i] += q[1].parse::<f64>()?;
                }
                Plant::Parts(x)
            }
            ["term", name, factor] => Plant::Term(place(&TERMS, name)?, factor.parse()?),
            ["edge", rate] => Plant::Edge(rate.parse()?),
            ["value", step, point, field, change] => Plant::Value {
                step: step.parse()?,
                point: point.parse()?,
                field: place(&NAMES, field)?,
                change: change.parse()?,
            },
            _ => {
                return stop(format!(
                    "plant={s}: see the head of solver/examples/trace_state.rs"
                ));
            }
        })
    }
    /// The rates with the planted part.
    fn rates(&self, g: &Z4cGrid, p: &Z4cParams, dissipation: f64) -> Vec<f64> {
        match *self {
            Plant::Parts(ref x) => {
                let mut r = g.rhs(p, dissipation * (1.0 + x[0]));
                if x[PARTS.len()..].iter().any(|v| *v != 0.0) {
                    let (_, terms, _) = rates_and_terms(g, p, dissipation);
                    for (factor, term) in x[PARTS.len()..].iter().zip(&terms) {
                        r.iter_mut().zip(term).for_each(|(r, t)| *r += factor * t);
                    }
                }
                let Shift::GammaDriver { eta, coefficient } = p.gauge.shift else {
                    return r; // (`evolve` has refused it)
                };
                let c = match coefficient {
                    DriverCoefficient::One => 1.0,
                    DriverCoefficient::ThreeQuarters => 0.75,
                };
                let [nx, ny, nz] = g.dims();
                for q in 0..nx * ny * nz {
                    let b = q * F;
                    let u = &g.raw()[b..b + F];
                    let lapse = u[Z_ALPHA];
                    let k = u[Z_KHAT] + 2.0 * u[Z_THETA];
                    r[b + Z_ALPHA] -= 2.0 * lapse * k * ((1.0 + x[4]) * lapse.powf(x[5]) - 1.0);
                    for i in 0..3 {
                        r[b + Z_BETA + i] +=
                            c * u[Z_GAM + i] * ((1.0 + x[2]) * lapse.powf(x[3]) - 1.0)
                                - x[1] * eta * u[Z_BETA + i];
                    }
                    if x[6] != 0.0 || x[7] != 0.0 {
                        let (_, adv) = derivatives(g, [q / (ny * nz), (q / nz) % ny, q % nz]);
                        r[b + Z_ALPHA] += x[6] * adv[Z_ALPHA];
                        (0..3).for_each(|i| r[b + Z_BETA + i] += x[7] * adv[Z_BETA + i]);
                    }
                }
                r
            }
            Plant::Term(q, factor) => {
                let (mut r, terms, _) = rates_and_terms(g, p, dissipation);
                r.iter_mut()
                    .zip(&terms[q])
                    .for_each(|(r, t)| *r += factor * t);
                r
            }
            Plant::Edge(rate) => {
                let mut r = g.rhs(p, dissipation);
                let n = g.n();
                for q in 0..n * n * n {
                    if [q / (n * n), (q / n) % n, q % n]
                        .iter()
                        .any(|v| *v < BAND || *v >= n - BAND)
                    {
                        r[q * F + Z_ALPHA] += rate;
                    }
                }
                r
            }
            _ => g.rhs(p, dissipation),
        }
    }
}

/// One step of a Runge–Kutta method of lower order with the planted rates: the midpoint method (2) or Kutta's (3).
fn lower_step(
    g: &mut Z4cGrid,
    dt: f64,
    p: &Z4cParams,
    dissipation: f64,
    plant: &Plant,
    order: usize,
) {
    let start = g.raw().to_vec();
    let at = |parts: &[(f64, &Vec<f64>)]| {
        let mut out = g.clone();
        for (factor, k) in parts {
            out.raw_mut()
                .iter_mut()
                .zip(k.iter())
                .for_each(|(v, k)| *v += factor * dt * k);
        }
        out
    };
    let k1 = plant.rates(g, p, dissipation);
    let k2 = plant.rates(&at(&[(0.5, &k1)]), p, dissipation);
    if order == 2 {
        g.raw_mut()
            .iter_mut()
            .zip(&start)
            .zip(&k2)
            .for_each(|((v, y), k)| *v = y + dt * k);
        return;
    }
    let k3 = plant.rates(&at(&[(-1.0, &k1), (2.0, &k2)]), p, dissipation);
    for (i, v) in g.raw_mut().iter_mut().enumerate() {
        *v = start[i] + dt / 6.0 * (k1[i] + 4.0 * k2[i] + k3[i]);
    }
}

/// An explicit Runge–Kutta method: the rows of its table from the second on, then the weights.
struct Method {
    rows: Vec<Vec<f64>>,
    weights: Vec<f64>,
}

impl Method {
    /// `0.5;-1,2;W1,W2,W3`: every row has one number more than the one before it, the weights one more than the last row.
    fn parse(s: &str) -> Result<Self, Failure> {
        let mut rows = s
            .split(';')
            .map(|r| r.split(',').map(|v| v.parse()).collect())
            .collect::<Result<Vec<Vec<f64>>, _>>()?;
        if rows.iter().enumerate().any(|(i, r)| r.len() != i + 1) {
            return stop(format!("method={s}: rows of 1, 2, 3 ... numbers"));
        }
        let weights = rows.pop().unwrap_or_default();
        if (weights.iter().sum::<f64>() - 1.0).abs() > 1e-12 {
            return stop(format!("method={s}: the weights do not add up to 1"));
        }
        Ok(Self { rows, weights })
    }

    fn step(&self, g: &mut Z4cGrid, dt: f64, rates: impl Fn(&Z4cGrid) -> Vec<f64>) {
        let start = g.raw().to_vec();
        let mut k = vec![rates(g)];
        let ahead = |g: &mut Z4cGrid, factors: &[f64], k: &[Vec<f64>]| {
            for (i, v) in g.raw_mut().iter_mut().enumerate() {
                *v = start[i] + dt * factors.iter().zip(k).map(|(a, k)| a * k[i]).sum::<f64>();
            }
        };
        for row in &self.rows {
            ahead(g, row, &k);
            k.push(rates(g));
        }
        ahead(g, &self.weights, &k);
    }
}

/// tr A = 0 at every point, as a code that takes the trace out after its step; the determinant is left as it is.
fn take_out_the_trace(g: &mut Z4cGrid) {
    for u in g.raw_mut().chunks_exact_mut(F) {
        let metric: [f64; 6] = std::array::from_fn(|c| u[Z_GT + c]);
        let inv = inverse(&metric);
        let mut trace = 0.0;
        for i in 0..3 {
            for j in 0..3 {
                trace += inv[sym6(i, j)] * u[Z_AT + sym6(i, j)];
            }
        }
        (0..6).for_each(|c| u[Z_AT + c] -= metric[c] * trace / 3.0);
    }
}

/// One classical Runge–Kutta step of fourth order with the planted rates, in the order of operations of `Z4cGrid::step_rk4`.
fn step(g: &mut Z4cGrid, dt: f64, p: &Z4cParams, dissipation: f64, plant: &Plant) {
    let start = g.raw().to_vec();
    let mut sum = plant.rates(g, p, dissipation);
    let mut k = sum.clone();
    for (ahead, weight) in [(0.5 * dt, 2.0), (0.5 * dt, 2.0), (dt, 1.0)] {
        let mut stage = g.clone();
        stage
            .raw_mut()
            .iter_mut()
            .zip(&start)
            .zip(&k)
            .for_each(|((s, y), k)| *s = y + ahead * k);
        k = plant.rates(&stage, p, dissipation);
        sum.iter_mut().zip(&k).for_each(|(a, k)| *a += weight * k);
    }
    g.raw_mut()
        .iter_mut()
        .zip(&sum)
        .for_each(|(v, a)| *v += dt / 6.0 * a);
}

fn evolve(folder: &Path, mut keys: Settings) -> Result<(), Failure> {
    let (mut g, dt, mut settings) = match keys.remove("from") {
        Some(file) => {
            let (g, t, settings) = read(Path::new(&file))?;
            if t != 0.0 {
                return stop("a run goes on from a state at time 0 only");
            }
            let dt = keys.remove("dt").ok_or("from= needs dt=")?.parse()?;
            (g, dt, settings)
        }
        None => case(&keys.remove("case").unwrap_or_default(), &mut keys)?,
    };
    let mut take = |k: &str, d: f64| keys.remove(k).map_or(Ok(d), |v| v.parse::<f64>());
    let (t_end, every, noise) = (
        take("t_end", 1.0)?,
        take("every", 1.0)? as usize,
        take("noise", 0.0)?,
    );
    let trace_free = take("trace_free", 0.0)? != 0.0;
    let plant = keys
        .remove("plant")
        .map_or(Ok(Plant::Nothing), |s| Plant::parse(&s))?;
    let method = keys
        .remove("method")
        .map(|s| Method::parse(&s))
        .transpose()?;
    if method.is_some()
        && !match &plant {
            Plant::Nothing => true,
            Plant::Parts(x) => x[8] == 0.0 && x[9] == 0.0,
            _ => false,
        }
    {
        return stop("method= goes with plant=parts without rk3 and rk2, or without a plant");
    }
    settings.extend(keys);
    let (p, dissipation) = parameters(&settings)?;
    if let Plant::Parts(x) = &plant {
        let whole = |v: f64| v == 0.0 || v == 1.0;
        if !(whole(x[8]) && whole(x[9]) && x[8] * x[9] == 0.0) {
            return stop("rk3 and rk2 are 0 or 1, and not both");
        }
        if !matches!(p.gauge.shift, Shift::GammaDriver { .. }) || p.gauge.lapse != Lapse::OnePlusLog
        {
            return stop("parts are for 1+log slicing with a Gamma driver");
        }
    }
    if matches!(plant, Plant::Edge(_)) && g.boundary() == Z4cBoundary::Periodic {
        return stop("a periodic grid has no edge");
    }
    if noise != 0.0 {
        let mut state = 0x9E37_79B9_7F4A_7C15u64;
        for v in g.raw_mut() {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            *v *= 1.0 + noise * (2.0 * (state >> 11) as f64 / (1u64 << 53) as f64 - 1.0);
        }
    }
    std::fs::create_dir_all(folder)?;
    let save = |g: &Z4cGrid, s: usize| {
        write(
            &folder.join(format!("{s:06}.state")),
            "state",
            None,
            s as f64 * dt,
            g,
            g.raw(),
            &settings,
            &ledger(g),
        )
    };
    save(&g, 0)?;
    for s in 1..=(t_end / dt).round() as usize {
        match plant {
            _ if method.is_some() => {
                if let Some(m) = &method {
                    m.step(&mut g, dt, |g| plant.rates(g, &p, dissipation));
                }
            }
            Plant::Nothing | Plant::Value { .. } => g.step_rk4(dt, &p, dissipation),
            Plant::Parts(ref x) if x[8] != 0.0 => {
                lower_step(&mut g, dt, &p, dissipation, &plant, 3)
            }
            Plant::Parts(ref x) if x[9] != 0.0 => {
                lower_step(&mut g, dt, &p, dissipation, &plant, 2)
            }
            _ => step(&mut g, dt, &p, dissipation, &plant),
        }
        if trace_free {
            take_out_the_trace(&mut g);
        }
        if let Plant::Value {
            step,
            point,
            field,
            change,
        } = plant
            && step == s
        {
            g.raw_mut()[point * F + field] += change;
        }
        if !g.raw().iter().all(|v| v.is_finite()) {
            return stop(format!("not finite at t = {}", s as f64 * dt));
        }
        if s % every == 0 {
            save(&g, s)?;
        }
    }
    Ok(())
}

fn rates(state: &Path, folder: &Path, mut keys: Settings) -> Result<(), Failure> {
    let (g, t, mut settings) = read(state)?;
    let plant = keys
        .remove("plant")
        .map_or(Ok(Plant::Nothing), |s| Plant::parse(&s))?;
    settings.extend(keys);
    let (p, dissipation) = parameters(&settings)?;
    let (_, terms, unequal) = rates_and_terms(&g, &p, dissipation);
    let r = plant.rates(&g, &p, dissipation);
    if unequal > 0 && matches!(p.formulation, Formulation::Z4c | Formulation::Bssn) {
        return stop(format!(
            "the terms do not add up to the solver's rates at {unequal} values"
        ));
    }
    std::fs::create_dir_all(folder)?;
    write(
        &folder.join("rates.state"),
        "rates",
        None,
        t,
        &g,
        &r,
        &settings,
        &[],
    )?;
    for (name, v) in TERMS.iter().zip(&terms) {
        write(
            &folder.join(format!("term_{name}.state")),
            "rates",
            Some(name),
            t,
            &g,
            v,
            &settings,
            &[],
        )?;
    }
    Ok(())
}

/// A state written and read back gives the evolution's own rates and its own next step, to the last bit; the terms add up.
fn self_test(folder: &Path) -> Result<(), Failure> {
    std::fs::create_dir_all(folder)?;
    let unequal = |a: &[f64], b: &[f64]| {
        a.iter()
            .zip(b)
            .filter(|(x, y)| x.to_bits() != y.to_bits())
            .count()
    };
    let mut wrong = 0;
    for name in ["wave", "box", "wave2", "box2"] {
        let mut keys: Settings = [
            ("amplitude", "0.05"),
            ("wavelength", "2"),
            ("points", "40"),
            ("shifted", "1"),
            ("width", "2"),
            ("spacing", "0.6"),
        ]
        .map(|(k, v)| (k.to_string(), v.to_string()))
        .into();
        let (mut g, dt, settings) = case(name, &mut keys)?;
        let (p, dissipation) = parameters(&settings)?;
        (0..5).for_each(|_| g.step_rk4(dt, &p, dissipation));
        let file = folder.join(format!("self_test_{name}.state"));
        write(
            &file,
            "state",
            None,
            5.0 * dt,
            &g,
            g.raw(),
            &settings,
            &ledger(&g),
        )?;
        let (mut back, t, s) = read(&file)?;
        let (q, eps) = parameters(&s)?;
        let own = g.rhs(&p, dissipation);
        let (r, terms, pieces) = rates_and_terms(&back, &q, eps);
        let size = own.iter().fold(0.0f64, |m, v| m.max(v.abs()));
        let sum = (0..own.len())
            .map(|i| (terms.iter().map(|t| t[i]).sum::<f64>() - own[i]).abs())
            .fold(0.0, f64::max);
        let mut ours = back.clone();
        g.step_rk4(dt, &p, dissipation);
        back.step_rk4(dt, &q, eps);
        step(&mut ours, dt, &q, eps, &Plant::Edge(0.0).pick(name));
        let counts = [
            unequal(&r, &own),
            pieces,
            unequal(back.raw(), g.raw()),
            unequal(ours.raw(), g.raw()),
        ];
        println!(
            "{name}, t = {t}: values that differ: rates {}, start of the terms {}, next step {}, next step with this program's own Runge-Kutta {}, of {}; sum of the terms less the rates: at most {:.1e} of the largest rate",
            counts[0],
            counts[1],
            counts[2],
            counts[3],
            own.len(),
            sum / size
        );
        for (term, v) in TERMS.iter().zip(&terms) {
            println!(
                "    {term:18} at most {:.2e}",
                v.iter().fold(0.0f64, |m, v| m.max(v.abs()))
            );
        }
        wrong += counts.iter().sum::<usize>() + (sum > 1e-13 * size) as usize;
    }
    if wrong > 0 {
        stop("the self-test failed")
    } else {
        Ok(())
    }
}

impl Plant {
    /// A plant without effect that still goes through this program's own rates.
    fn pick(self, case: &str) -> Self {
        if case.starts_with("wave") {
            Plant::Term(0, 0.0)
        } else {
            self
        }
    }
}

fn main() -> Result<(), Failure> {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (words, pairs): (Vec<&String>, Vec<&String>) = a.iter().partition(|s| !s.contains('='));
    let keys: Settings = pairs
        .iter()
        .map(|s| {
            s.split_once('=')
                .map(|(k, v)| (k.to_string(), v.to_string()))
                .unwrap()
        })
        .collect();
    match words.iter().map(|s| s.as_str()).collect::<Vec<_>>()[..] {
        ["evolve", folder] => evolve(Path::new(folder), keys),
        ["rates", state, folder] => rates(Path::new(state), Path::new(folder), keys),
        ["self-test", folder] => self_test(Path::new(folder)),
        _ => stop("see the head of solver/examples/trace_state.rs"),
    }
}
