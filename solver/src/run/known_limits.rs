//! Warnings of failures and limits that runs of ours have shown and that a run file gives away: a hole off the grid's middle, a star whose
//! thin matter is reset, or lost with WENO-Z, a leakage on large cells, strong density waves on a coarse grid, a hole with CCZ4's covariant system, a magnetic field whose waves reach the outer edge, and a field or its damping too fast for the time step. Said by `roemer check` ([`RunFile::warnings`])
//! and in the log at the start of a run; never a refusal.
//!
//! Every limit is a value that failed in a run. Between it and the first value known to be good nothing is said. The list of what was
//! looked at: `context_ai_assisted_development/08_documentation/check_warnings_0.18.md`.

use super::runfile::{InitialDataSpec, RunFile};
use crate::hydro::fluid_scheme::Reconstruction;
use crate::hydro::neutrinos::piece::{self, NeutrinoSpec};
use crate::spacetime::cosmology::run::CosmologySpec;
use crate::spacetime::damping::{DampingLimit, DAMPING_SHARE};

/// The distance of a hole at rest from the grid's middle, over its mass, that was seen to grow smaller: 1.0 with a mass of 1.25
/// (`verification/off-centre-hole/PLAN.md` at commit c9d933bd). A hole half a cell off, as punctures are placed, is far below it.
pub const OFF_CENTRE: f64 = 0.8;

/// `threshold` × `rho_atm` over the star's central density with which a star lost 1.5 to 6.4 % of its rest mass by t = 100: 1e-6 over 1.28e-3
/// (`verification/soft-checks/lost_mass/README.md` at commit d053c2da).
pub const RESET_DENSITY: f64 = 1e-6 / 1.28e-3;

/// `threshold` × `rho_atm` over the star's central density, and the time, with which a star at rest lost 1 % of its rest mass with WENO-Z: 1e-8 over
/// 1.28e-3, by 4.4 ms at spacing 0.5 (`verification/soft-checks/star_drift/README.md` at commit c0782fd4) and by 4.9 ms at 0.375.
/// Both were on one box; the warning is given on refined boxes too. The time is for that central density and goes with one over its square root.
pub const WENOZ_LOSS: (f64, f64) = (1e-8 / 1.28e-3, 893.0);

/// The spacing with which the leakage gave 59 to 64 % of its limit (`verification/neutrino-leakage-convergence/RESULTS.md`).
pub const LEAKAGE_SPACING: f64 = 0.15;

/// The amplitude A_ζ and the cells per wave of the spectrum's peak with which the gravitational waves came out too weak
/// (`verification/cosmology-fine-grid/results/README.md`: 256 points for 20 waves).
pub const STRONG_WAVES: (f64, f64) = (0.01, 12.8);

/// The mass of a field times the coarsest time step up to which the fourth-order Runge–Kutta scheme is stable: √8, the end of its stability region on the
/// imaginary axis. A field of mass μ oscillates at μ or faster.
pub const FIELD_LIMIT: f64 = 2.0 * std::f64::consts::SQRT_2;

/// A little room for decimal numbers that do not come out exactly.
const ROUNDING: f64 = 1e-9;

/// One line for each limit that `rf` passes.
/// (No "t = " in them: that marks the lines of a run's progress in its log.)
pub(crate) fn warnings(rf: &RunFile) -> Vec<String> {
    // (with a fixed spacetime no hole moves, and the loss of a star was not measured)
    let evolved = [off_centre, reset_matter, wenoz_loses_mass, strong_waves, shrinks_with_ccz4, heavy_field, strong_gauss_damping].into_iter().filter(|_| !rf.evolution.cowling);
    evolved.chain([leakage as fn(&RunFile) -> Option<String>, magnetic_edge]).filter_map(|limit| limit(rf)).collect()
}

/// One hole at rest, away from the middle of a grid whose edge light reaches during the run.
fn off_centre(rf: &RunFile) -> Option<String> {
    let (mass, position, momentum) = match &rf.initial_data {
        InitialDataSpec::Punctures(p, _) if p.len() == 1 => (p[0].mass, p[0].position, p[0].momentum),
        InitialDataSpec::Xcts(x) if x.black_holes.len() == 1 && x.star.is_none() => (x.black_holes[0].mass, x.black_holes[0].position, x.black_holes[0].momentum),
        _ => return None,
    };
    let g = &rf.grid;
    let off = (0..3).map(|a| (position[a] - g.centre[a]).powi(2)).sum::<f64>().sqrt();
    let edge = (g.points - 1) as f64 / 2.0 * g.spacing;
    if g.periodic || momentum != [0.0; 3] || off < OFF_CENTRE * mass * (1.0 - ROUNDING) || rf.evolution.t_end <= edge {
        return None;
    }
    Some(format!(
        "warning: the black hole is {off:.3} away from the middle of the grid, and the outer edge at {edge} will make it move towards the middle: in our tests a hole 1.0 away, with the edge at 12, moved by 0.02 within a time of 30 and by 0.06 within 40. Put it at the middle ([grid] centre), or the edge farther away than t_end = {}",
        rf.evolution.t_end
    ))
}

/// A black hole with CCZ4 and κ₃ = 1 (`verification/fuka-hole/PLAN.md`, section 9).
fn shrinks_with_ccz4(rf: &RunFile) -> Option<String> {
    use crate::spacetime::z4c::Formulation;
    let (formulation, damping) = (rf.gauge.params.formulation, rf.gauge.params.damping);
    let hole = !rf.initial_data.puncture_positions().is_empty() || crate::initial_data::fuka_hole::HoleSpec::of(rf).is_some();
    if formulation != Formulation::Ccz4 || !hole || damping.kappa1 == 0.0 || damping.kappa3 < 1.0 {
        return None;
    }
    Some(
        "warning: formulation = \"ccz4\" with a black hole and kappa3 = 1: the hole can lose mass until nothing is left of it. In our tests a spinning hole had lost 3.4 % of its irreducible mass within a time of 100 masses, and 0.02 % with 0.5. Set [evolution.damping] kappa3 = 0.5, or use Z4c, the default"
            .into(),
    )
}

/// The coarsest time step of a run of boson or Proca stars, whose field has mass 1 (the unit of their run files), and the initial data's table.
fn field_step(rf: &RunFile) -> Option<(f64, &str, &toml::Table)> {
    let (kind, table) = rf.initial_data.registered().filter(|(k, _)| matches!(*k, "boson_star" | "proca_star"))?;
    Some((rf.evolution.courant * rf.grid.spacing, kind, table))
}

/// What one step of size `z` (frequency × time step) leaves of an oscillation's amplitude.
fn amplitude_left(z: f64) -> f64 {
    (1.0 - z.powi(6) / 72.0 + z.powi(8) / 576.0).max(0.0).sqrt()
}

/// A field that oscillates too fast for the step of the coarsest level. From [`DAMPING_SHARE`] of the limit on a step takes a large part of the field there.
fn heavy_field(rf: &RunFile) -> Option<String> {
    let (dt, ..) = field_step(rf)?;
    if dt <= DAMPING_SHARE * FIELD_LIMIT {
        return None;
    }
    let what = if dt > FIELD_LIMIT { "the field grows there without limit".to_string() } else { format!("every step takes {:.0} % of the field there", 100.0 * (1.0 - amplitude_left(dt))) };
    Some(format!(
        "warning: the field oscillates too fast for the coarsest time step {dt:.4}: its mass (1 in these units) x time step is {dt:.3}, the time integrator is stable up to {FIELD_LIMIT:.3}, and {what}. Use a smaller [grid] spacing or [evolution] courant; with a time step of 1 a step takes {:.1} %",
        100.0 * (1.0 - amplitude_left(1.0))
    ))
}

/// A damping of the Proca field's Gauss constraint that is too strong for the step of the coarsest level (for a lapse of 1).
fn strong_gauss_damping(rf: &RunFile) -> Option<String> {
    let (dt, kind, table) = field_step(rf)?;
    if kind != "proca_star" {
        return None;
    }
    let (gauss, limit) = (crate::fields::proca::star::ProcaStarSpec::from_table(table).ok()?.kappa, DampingLimit::Rk4.value());
    if gauss * dt <= DAMPING_SHARE * limit {
        return None;
    }
    let what = if gauss * dt > limit { "the field grows without limit" } else { "this is close to where the field grows without limit" };
    Some(format!(
        "warning: [evolution.damping] gauss = {gauss} is too strong for the coarsest time step {dt:.4}: damping rate x time step is {:.3}, the time integrator is stable up to {limit}, and {what}. Use a gauss below {:.3}, or a smaller [grid] spacing or [evolution] courant",
        gauss * dt,
        DAMPING_SHARE * limit / dt
    ))
}

/// A star with a dense cut-off below which matter is set to the atmosphere.
fn reset_matter(rf: &RunFile) -> Option<String> {
    let (rho_atm, rho_c) = match &rf.initial_data {
        InitialDataSpec::Tov { rho_atm, rho_c, .. } => (*rho_atm, *rho_c),
        InitialDataSpec::Stars { rho_atm, stars, .. } => (*rho_atm, stars.iter().map(|s| s.rho_c).fold(f64::INFINITY, f64::min)),
        InitialDataSpec::Xcts(x) => x.star.as_ref().map(|s| (s.rho_atm, s.rho_c))?,
        _ => return None,
    };
    let atmosphere = &rf.evolution.atmosphere;
    let cut = atmosphere.threshold * rho_atm;
    // (with a profile the cut-off at the star's surface is another one)
    if atmosphere.profile.is_some() || cut < RESET_DENSITY * rho_c * (1.0 - ROUNDING) {
        return None;
    }
    Some(format!(
        "warning: [fluid.atmosphere] threshold × rho_atm = {cut:.1e} is {:.1e} of the star's central density {rho_c}: matter thinner than that is deleted at the star's surface at every step. In our tests a star at rest lost 1.5 to 6.4 % of its rest mass within a time of 100 with {RESET_DENSITY:.1e}, and 0.01 % with a hundredth of it. Give a smaller rho_atm or threshold, and look at rest_mass of the observer fluid",
        cut / rho_c
    ))
}

/// One star at rest, for a long time, with WENO-Z and an atmosphere that takes the thin matter of its surface.
/// (A cut-off as dense as [`RESET_DENSITY`] has the warning of [`reset_matter`].)
fn wenoz_loses_mass(rf: &RunFile) -> Option<String> {
    let (rho_atm, rho_c) = match &rf.initial_data {
        InitialDataSpec::Tov { rho_atm, rho_c, pressure_factor, velocity, .. } if *pressure_factor == 1.0 && *velocity == 0.0 => (*rho_atm, *rho_c),
        InitialDataSpec::Stars { rho_atm, stars, .. } if stars.len() == 1 && stars[0].velocity == [0.0; 3] => (*rho_atm, stars[0].rho_c),
        _ => return None,
    };
    let (e, a) = (&rf.evolution, &rf.evolution.atmosphere);
    let (cut, (least, time)) = (a.threshold * rho_atm / rho_c, WENOZ_LOSS);
    let long = e.t_end >= time * (1.28e-3 / rho_c).sqrt();
    if e.fluid_scheme.reconstruction != Reconstruction::WenoZ || !long || a.profile.is_some() || cut < least * (1.0 - ROUNDING) || cut >= RESET_DENSITY * (1.0 - ROUNDING) {
        return None;
    }
    Some(format!(
        "warning: [fluid] reconstruction = \"wenoz\" with [fluid.atmosphere] threshold × rho_atm = {:.1e}, {cut:.1e} of the star's central density {rho_c}, in a run to {}: the star can lose rest mass at its surface. In our tests a star at rest on one box without refinement lost 1.1 % of it in 4.9 ms with {least:.1e}, and 1.1e-7 of it with threshold = 1.0 and rho_atm = 1e-13 for a central density of 1.28e-3. Set these two, and look at rest_mass of the observer fluid",
        cut * rho_c,
        e.t_end
    ))
}

/// The leakage on cells larger than the layer from which the neutrinos come.
fn leakage(rf: &RunFile) -> Option<String> {
    if !matches!(piece::of(rf), Ok(Some(NeutrinoSpec::Leakage(_)))) {
        return None;
    }
    let finest = rf.grid.spacing / (1u64 << (rf.grid.levels - 1)) as f64;
    (finest >= LEAKAGE_SPACING * (1.0 - ROUNDING)).then(|| {
        format!(
            "warning: [neutrinos] scheme = \"leakage\" with a finest spacing of {finest}: the luminosities are expected to be too low. In our tests a hot neutron star gave 13 to 20 % of the limit for zero spacing with 0.6, 59 to 64 % with {LEAKAGE_SPACING} and 79 to 87 % with 0.075. Do not rely on them without a finer grid"
        )
    })
}

/// A magnetic field whose gauge waves, which travel at the speed of light, reach an outer edge that turns them into a field
/// (`verification/frontier-bns/results/magnetised_star/README.md`, "The outer boundary"). The one limit here that is not a value that failed:
/// how large the false field gets depends on how near the matter is, and a run gives no other sign of it.
fn magnetic_edge(rf: &RunFile) -> Option<String> {
    use crate::hydro::mhd::OuterPotential;
    let outer = rf.evolution.mhd.as_ref()?.outer;
    let g = &rf.grid;
    if outer == OuterPotential::Gradient || g.periodic {
        return None;
    }
    let half = (g.points - 1) as f64 / 2.0 * g.spacing;
    let mut stars = rf.initial_data.star_positions();
    if stars.is_empty() {
        stars.push(g.centre);
    }
    let way = stars.iter().flat_map(|p| (0..3).map(move |a| half - (p[a] - g.centre[a]).abs())).fold(f64::INFINITY, f64::min);
    if rf.evolution.t_end <= way {
        return None;
    }
    Some(format!(
        "warning: light from the star reaches the outer edge, {way:.1} away from its centre, before t_end = {}, and [fluid.magnetic] outer_boundary = \"{}\" then makes a magnetic field there that should not exist. In our tests of one star until a time of 560 this field held 0.59 of the star's magnetic energy with \"extrapolate\" and the edge 1.3 star radii from the centre, and 2e-9 of it with 2.2 radii; in a neutron-star binary with the edge at 1024 it held about 1e-7 until 9800. Put the edge farther away than t_end, or look at b2 in the outermost cells of level 1. With matter near the edge set outer_boundary = \"gradient\", which does not make this field",
        rf.evolution.t_end,
        outer.name()
    ))
}

/// A universe with strong density waves on a grid too coarse for the gravitational waves that they make.
fn strong_waves(rf: &RunFile) -> Option<String> {
    let spec = CosmologySpec::of(rf).ok()?;
    let spectrum = spec.curvature?.spectrum;
    let cells = 2.0 * std::f64::consts::PI / spectrum.k_star / (spec.length / rf.grid.points as f64);
    let (amplitude, most) = STRONG_WAVES;
    if spectrum.amplitude < amplitude * (1.0 - ROUNDING) || cells > most * (1.0 + ROUNDING) {
        return None;
    }
    Some(format!(
        "warning: [initial_data] a_zeta = {} with {cells:.1} cells per wave of k_star: the grid is too coarse for the gravitational waves of such strong density waves. In our tests with a_zeta = 0.01 the peak of their spectrum was 24 % too low with {most} cells, and within 1 % with 19.2. Give the box more points",
        spectrum.amplitude
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::run::runfile::parse;

    const HOLE: &str = "format = 4\ndefaults = \"0.17\"\nsystem = \"vacuum\"\n[grid]\nspacing = 1.0\npoints = 25\nlevels = 4\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nbare_mass = 1.25\nposition = [0.0625, 0.0625, 1.0]\n[gauge]\ninitial = \"pre_collapsed\"\neta = 2.0\n[evolution]\nt_end = 40.0\n[evolution.damping]\nkappa1 = 0.02\n";
    const STAR: &str = "format = 4\ndefaults = \"0.17\"\nsystem = \"fluid\"\n[grid]\nspacing = 0.5\npoints = 65\n[initial_data]\nkind = \"tov\"\nrho_c = 1.28e-3\nk = 100.0\n[fluid.eos]\nkind = \"gamma_law\"\ngamma = 2.0\n[fluid.atmosphere]\nrho_atm = 1e-8\n[gauge]\neta = 2.0\n[evolution]\nt_end = 100.0\n[evolution.damping]\nkappa1 = 0.02\n";
    const UNIVERSE: &str = "format = 4\ndefaults = \"0.17\"\nsystem = \"cosmology\"\n[grid]\npoints = 256\nspacing = 0.02454369260617026\n[boundary]\nkind = \"periodic\"\n[initial_data]\nkind = \"curvature_perturbation\"\na_zeta = 1e-2\nsigma = 0.05\nk_star = 20.0\nh0 = 100.0\nseed = 1\n[evolution]\nt_end = 6.283185307179586\nformulation = \"bssn\"\n";

    /// `text` with each replacement made, which must find its place once.
    fn read(text: &str, changes: &[(&str, &str)]) -> RunFile {
        let mut text = text.to_string();
        for (from, to) in changes {
            assert_eq!(text.matches(from).count(), 1, "{from}");
            text = text.replace(from, to);
        }
        parse(&text).unwrap_or_else(|e| panic!("{e}\n{text}"))
    }

    /// The one warning of `rf`, which `roemer check` says too.
    fn only(rf: &RunFile) -> String {
        let found = warnings(rf);
        assert_eq!(found.len(), 1, "{found:?}");
        assert!(rf.warnings().contains(&found[0]) && !found[0].contains("t = ") && !found[0].contains('\n'), "{found:?}");
        println!("{}", found[0]);
        found[0].clone()
    }

    fn silent(rf: &RunFile) {
        assert_eq!(warnings(rf), Vec::<String>::new());
    }

    /// CCZ4 with κ₃ = 1 and a hole; not with 0.5, without damping, with the other formulations, or without a hole.
    #[test]
    fn a_hole_with_the_covariant_ccz4_is_warned_of() {
        let middle = ("position = [0.0625, 0.0625, 1.0]", "position = [0.0625, 0.0625, 0.0625]");
        let mut rf = read(HOLE, &[middle]);
        silent(&rf);
        rf.gauge.params.formulation = crate::spacetime::z4c::Formulation::Ccz4;
        assert!(only(&rf).contains("kappa3 = 0.5"));
        let mut half = rf.clone();
        half.gauge.params.damping.kappa3 = 0.5;
        silent(&half);
        let mut undamped = rf.clone();
        undamped.gauge.params.damping.kappa1 = 0.0;
        silent(&undamped);
        let mut star = read(STAR, &[("rho_atm = 1e-8", "rho_atm = 1e-10")]);
        star.gauge.params.formulation = crate::spacetime::z4c::Formulation::Ccz4;
        silent(&star);
    }

    const BOSON: &str = "format = 4\ndefaults = \"0.17\"\nsystem = \"complex_scalar\"\n[grid]\nspacing = 5.6\npoints = 33\nlevels = 3\n[initial_data]\nkind = \"boson_star\"\n[[initial_data.star]]\ncentral_amplitude = 0.02\nposition = [0.0, 0.0, 0.0]\n[gauge]\neta = 0.5\n[evolution]\nt_end = 100.0\n[evolution.damping]\nkappa1 = 0.02\n";

    /// √8 is the end of the scheme's stability on the imaginary axis: |R(iz)| ≤ 1 up to it, above 1 after.
    #[test]
    fn the_limit_of_a_field_is_that_of_the_scheme() {
        // (R(iz) = 1 + iz − z²/2 − iz³/6 + z⁴/24)
        let size = |z: f64| (1.0 - z * z / 2.0 + z.powi(4) / 24.0).hypot(z - z.powi(3) / 6.0);
        for i in 1..=1000 {
            let z = FIELD_LIMIT * i as f64 / 1000.0;
            assert!(size(z) <= 1.0 + 1e-12 && (size(z) - amplitude_left(z)).abs() < 1e-7, "{z}: {} {}", size(z), amplitude_left(z));
        }
        assert!(size(FIELD_LIMIT + 1e-3) > 1.0);
    }

    /// A field's mass against the coarsest step, which the levels and the finest spacing do not change; 1.4 is the head-on collision of this repository.
    #[test]
    fn a_field_too_fast_for_the_coarsest_step_is_warned_of() {
        silent(&read(BOSON, &[]));
        let w = only(&read(BOSON, &[("spacing = 5.6", "spacing = 10.0")]));
        assert!(w.contains("x time step is 2.500") && w.contains("every step takes"), "{w}");
        let w = only(&read(BOSON, &[("spacing = 5.6", "spacing = 12.0")]));
        assert!(w.contains("grows there without limit"), "{w}");
        silent(&read(BOSON, &[("spacing = 5.6", "spacing = 12.0"), ("t_end = 100.0", "t_end = 100.0\ncourant = 0.1")]));
    }

    #[test]
    fn a_damping_of_the_gauss_constraint_too_strong_for_the_step_is_warned_of() {
        let proca = BOSON.replace("complex_scalar", "proca").replace("boson_star", "proca_star").replace("central_amplitude", "central_potential").replace("spacing = 5.6", "spacing = 1.2");
        silent(&read(&proca, &[]));
        silent(&read(&proca, &[("kappa1 = 0.02", "kappa1 = 0.02\ngauss = 7.0")]));
        let w = only(&read(&proca, &[("kappa1 = 0.02", "kappa1 = 0.02\ngauss = 50.0")]));
        assert!(w.contains("gauss = 50") && w.contains("x time step is 15.000") && w.contains("a gauss below 7.427"), "{w}");
    }

    #[test]
    fn a_hole_off_the_middle_is_warned_of() {
        let w = only(&read(HOLE, &[]));
        assert!(w.contains("1.004 away") && w.contains("edge at 12 "), "{w}");
    }

    /// Half a cell off, about the hole, with a far edge, for a short time, moving, or two holes: nothing is said.
    #[test]
    fn a_hole_at_the_middle_is_not() {
        for change in [
            ("position = [0.0625, 0.0625, 1.0]", "position = [0.0625, 0.0625, 0.0625]"),
            ("points = 25", "points = 25\ncentre = [0.0, 0.0, 1.0]"),
            ("points = 25", "points = 89"),
            ("t_end = 40.0", "t_end = 10.0"),
            ("bare_mass = 1.25", "bare_mass = 1.25\nmomentum = [0.0, 0.0, 0.1]"),
            ("[gauge]", "[[initial_data.puncture]]\nbare_mass = 1.25\nposition = [0.0625, 0.0625, -1.0]\n[gauge]"),
        ] {
            silent(&read(HOLE, &[change]));
        }
    }

    #[test]
    fn a_star_whose_thin_matter_is_deleted_is_warned_of() {
        let w = only(&read(STAR, &[]));
        assert!(w.contains("threshold × rho_atm = 1.0e-6 is 7.8e-4"), "{w}");
        // (the product counts, not the atmosphere's density alone)
        only(&read(STAR, &[("rho_atm = 1e-8", "rho_atm = 1e-10\nthreshold = 1e4")]));
    }

    #[test]
    fn a_star_with_a_thin_cut_off_is_not() {
        for atmosphere in ["rho_atm = 1e-10", "rho_atm = 1e-8\nthreshold = 1.0", "rho_atm = 1e-16"] {
            silent(&read(STAR, &[("rho_atm = 1e-8", atmosphere)]));
        }
    }

    /// WENO-Z, the default atmosphere and a long run together; each of them changed, or the star not at rest: nothing is said.
    #[test]
    fn a_star_that_loses_mass_with_wenoz_is_warned_of() {
        let (atmosphere, wenoz, long) = (("rho_atm = 1e-8", "rho_atm = 1e-10"), ("[fluid.eos]", "[fluid]\nreconstruction = \"wenoz\"\n[fluid.eos]"), ("t_end = 100.0", "t_end = 1000.0"));
        let w = only(&read(STAR, &[atmosphere, wenoz, long]));
        assert!(w.contains("threshold × rho_atm = 1.0e-8, 7.8e-6 of"), "{w}");
        assert!(only(&read(STAR, &[atmosphere, wenoz, long, ("points = 65", "points = 65\nlevels = 2")])).contains("on one box without refinement"));
        // (a dense cut-off has its own warning, and only that)
        assert!(only(&read(STAR, &[wenoz, long])).contains("matter thinner than that"));
        silent(&read(STAR, &[atmosphere, long]));
        silent(&read(STAR, &[atmosphere, wenoz]));
        silent(&read(STAR, &[("[fluid.eos]", "[fluid]\nreconstruction = \"ppm\"\n[fluid.eos]"), atmosphere, long]));
        silent(&read(STAR, &[("rho_atm = 1e-8", "rho_atm = 1e-13\nthreshold = 1.0"), wenoz, long]));
        silent(&read(STAR, &[("rho_atm = 1e-8", "rho_atm = 1e-10\nthreshold = 1.0"), wenoz, long]));
        silent(&read(STAR, &[atmosphere, wenoz, long, ("k = 100.0", "k = 100.0\npressure_factor = 0.9")]));
        let mut fixed = read(STAR, &[atmosphere, wenoz, long]);
        fixed.evolution.cowling = true;
        silent(&fixed);
    }

    /// The table that the leakage needs is not here, so its section is put into a star's file that is read.
    fn with_leakage(spacing: f64, scheme: &str) -> RunFile {
        let mut rf = read(STAR, &[("rho_atm = 1e-8", "rho_atm = 1e-10")]);
        rf.grid.spacing = spacing;
        rf.sections.insert("neutrinos".into(), format!("scheme = \"{scheme}\"").parse().unwrap());
        rf
    }

    #[test]
    fn a_leakage_on_large_cells_is_warned_of() {
        let w = only(&with_leakage(0.6, "leakage"));
        assert!(w.contains("finest spacing of 0.6"), "{w}");
        only(&with_leakage(0.15, "leakage"));
        // (the finest level counts)
        let mut two = with_leakage(0.3, "leakage");
        two.grid.levels = 2;
        only(&two);
        // (and a fixed spacetime changes nothing about it)
        let mut fixed = with_leakage(0.6, "leakage");
        fixed.evolution.cowling = true;
        only(&fixed);
    }

    #[test]
    fn a_leakage_on_small_cells_or_transport_is_not() {
        silent(&with_leakage(0.075, "leakage"));
        silent(&with_leakage(0.6, "m1"));
    }

    #[test]
    fn strong_waves_on_a_coarse_grid_are_warned_of() {
        let w = only(&read(UNIVERSE, &[]));
        assert!(w.contains("a_zeta = 0.01 with 12.8 cells"), "{w}");
    }

    /// The grid that came within 1 %, and the weaker waves of the runs that met their criteria.
    #[test]
    fn strong_waves_on_a_fine_grid_and_weak_ones_are_not() {
        silent(&read(UNIVERSE, &[("points = 256\nspacing = 0.02454369260617026", "points = 384\nspacing = 0.016362461737446838")]));
        silent(&read(UNIVERSE, &[("a_zeta = 1e-2", "a_zeta = 1e-3")]));
    }

    /// Every run file under `folder`.
    fn run_files(folder: &std::path::Path, found: &mut Vec<std::path::PathBuf>) {
        for path in std::fs::read_dir(folder).unwrap().map(|e| e.unwrap().path()) {
            // (what was made beside other codes is not read here)
            if path.is_dir() && path.file_name().is_some_and(|n| n != "side-by-side") {
                run_files(&path, found);
            } else if path.extension().is_some_and(|e| e == "toml") {
                found.push(path);
            }
        }
    }

    /// The star of `STAR`, its edge 16 away, with a magnetic field; not with the edge that continues a gradient, nor when the run ends before light is there.
    #[test]
    fn a_magnetic_field_that_reaches_the_edge_is_warned_of() {
        let field = |more: &str| format!("[fluid.magnetic]\na_b = 1.0\n{more}[fluid.eos]");
        let star = |more: &str, t_end: &str| read(STAR, &[("rho_atm = 1e-8", "rho_atm = 1e-10"), ("[fluid.eos]", &field(more)), ("t_end = 100.0", t_end)]);
        let w = only(&star("", "t_end = 100.0"));
        assert!(w.contains("16.0 away") && w.contains("outer_boundary = \"extrapolate\" then"), "{w}");
        assert!(only(&star("outer_boundary = \"fixed\"\n", "t_end = 16.5")).contains("\"fixed\" then"));
        silent(&star("outer_boundary = \"gradient\"\n", "t_end = 100.0"));
        silent(&star("", "t_end = 16.0"));
        // (the waves are there with a fixed spacetime too)
        let mut fixed = star("", "t_end = 100.0");
        fixed.evolution.cowling = true;
        only(&fixed);
    }

    /// Of the repository's own runs only those are warned of whose waves did come out too weak (two) or whose hole did shrink (one), and of the small files that spell every key
    /// (they are read, not run) the one with the leakage. The magnetised runs that light crosses are listed by themselves: their false field was small, or not looked for. Files of an extension, which only its program reads, are counted and named.
    #[test]
    fn the_repositorys_good_runs_are_not_warned_of() {
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("..");
        if !root.join("verification").is_dir() {
            return;
        }
        let mut files = Vec::new();
        for folder in ["verification", "benchmarks", "research", "solver/src/run/runfile/every_key"] {
            run_files(&root.join(folder), &mut files);
        }
        files.sort();
        let (mut read, mut unread, mut warned) = (0, Vec::new(), Vec::new());
        for path in &files {
            let text = std::fs::read_to_string(path).unwrap();
            if !text.lines().any(|l| l.starts_with("format = ")) {
                continue;
            }
            let name = path.strip_prefix(&root).unwrap().display().to_string();
            let found = if crate::run::runfile::is_gh(&text) {
                crate::spacetime::gh::runfile::parse(&text).map(|rf| rf.warnings().into_iter().filter(|w| w.contains("[boundary]")).collect()).map_err(|e| e.to_string())
            } else if crate::run::runfile::is_sgb(&text) {
                Ok(Vec::new())
            } else {
                crate::run::runfile::parse_in(&text, path.parent().unwrap(), crate::run::registry::Registry::builtin()).map(|rf| warnings(&rf)).map_err(|e| e.to_string())
            };
            match found {
                Ok(w) => {
                    read += 1;
                    w.into_iter().for_each(|w| warned.push(format!("{name}: {w}")));
                }
                Err(e) => unread.push(format!("{name}: {e}")),
            }
        }
        println!("{read} read, {} not read\n{}\nwarned of:\n{}", unread.len(), unread.join("\n"), warned.join("\n"));
        assert!(read > 150 && unread.iter().all(|u| u.contains("stationary_trumpet")), "{read} {unread:?}");
        let names: Vec<&str> = warned.iter().filter_map(|w| w.split_once(": ")).map(|w| w.0).collect();
        let (edge, names): (Vec<&str>, Vec<&str>) = names.into_iter().partition(|n| warned.iter().any(|w| w.starts_with(n) && w.contains("reaches the outer edge")));
        let crossed = |n: &&str| n.starts_with("verification/frontier-bns/runs/") || n.starts_with("verification/star-balance/fourth-order-metric/runs_0.18/magnetised_");
        assert!(edge.len() == 12 && edge.iter().all(crossed), "{edge:?}");
        assert_eq!(names, ["solver/src/run/runfile/every_key/star_leakage.toml", "verification/blind-cosmology/runs/sigw_n192_a1e-2.toml", "verification/blind-cosmology/runs/sigw_n256_a1e-2.toml", "verification/fuka-hole/runs-6/k3_one.toml"]);
    }
}
