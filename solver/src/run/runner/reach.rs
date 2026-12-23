//! How far out a box's spheres and shells may lie: checked when a run file is read, so that no sphere takes values
//! from points where the grid has none (they are zero there, without a word).

use super::{half_width, key_f64};
use crate::mesh::refinement_tree::RefinedTree;
use crate::run::runfile::{ObserveSpec, RunFile};
use crate::spacetime::z4c_grid::{ADM_MARGIN, PSI4_MARGIN};

/// The largest radius at `margin` cells from the faces of the coarsest box of `rf` (a hair more, for the rounding of
/// radii written as decimal numbers).
fn limit(rf: &RunFile, margin: f64) -> f64 {
    let g = &rf.grid;
    ((g.points - 1) as f64 / 2.0 - margin + 1e-9) * g.spacing
}

/// The default radius of an observer's sphere: 0.8 × `half`, or `margin` cells from the face where that is less.
fn default_radius(half: f64, h: f64, margin: f64) -> f64 {
    (0.8 * half).min(half - margin * h)
}

/// The radius of an `adm` observer on a box of half-width `half` and spacing `h`.
pub(crate) fn adm_radius(o: &ObserveSpec, half: f64, h: f64) -> f64 {
    key_f64(o, "radius", default_radius(half, h, ADM_MARGIN))
}

/// The radius of Ψ₄'s sphere on such a box, where none is given.
pub(crate) fn psi4_radius(half: f64, h: f64) -> f64 {
    default_radius(half, h, PSI4_MARGIN)
}

/// The finest level whose first box holds a sphere of Ψ₄ of radius `rad` (centred like level 0); level 0 if none does
/// (the radii were checked against it).
pub(crate) fn waves_level(r: &RefinedTree, rad: f64) -> usize {
    (0..r.levels.len()).rev().find(|&l| rad <= half_width(r, l) - (PSI4_MARGIN - 1e-9) * r.levels[l][0].grid.h() && r.levels[l][0].origin == r.levels[0][0].origin).unwrap_or(0)
}

/// The spheres of `rf`'s `waves`, `psi4` and `adm` observers with the margin each needs: (observer, radius, cells).
fn spheres(rf: &RunFile) -> Vec<(usize, f64, f64)> {
    let g = &rf.grid;
    let half0 = (g.points - 1) as f64 / 2.0 * g.spacing;
    let mut all = Vec::new();
    // (a cosmological run has observers of its own)
    if crate::spacetime::cosmology::run::is_cosmological(rf) {
        return all;
    }
    for (i, o) in rf.observe.iter().enumerate() {
        match o.kind.as_str() {
            "waves" => match o.keys.get("radii").and_then(|v| v.as_array()) {
                Some(a) => all.extend(a.iter().map(|v| (i, v.as_float().or(v.as_integer().map(|x| x as f64)).unwrap_or(f64::NAN), PSI4_MARGIN))),
                None => all.push((i, psi4_radius(half0, g.spacing), PSI4_MARGIN)),
            },
            "psi4" => all.push((i, key_f64(o, "radius", psi4_radius(half0, g.spacing)), PSI4_MARGIN)),
            "adm" => all.push((i, adm_radius(o, half0, g.spacing), ADM_MARGIN)),
            _ => {}
        }
    }
    all
}

/// The spheres of `rf` nearer to the face of the coarsest level than their margin, one message each. A format-3 file is
/// refused for the first; a run of a format-2 file, or of a run file built in code, says them in its log.
pub(crate) fn too_near(rf: &RunFile) -> Vec<String> {
    let g = &rf.grid;
    let half0 = (g.points - 1) as f64 / 2.0 * g.spacing;
    spheres(rf)
        .into_iter()
        .filter(|&(_, rad, margin)| !(rad <= limit(rf, margin)))
        .map(|(i, rad, margin)| {
            let (kind, most) = (&rf.observe[i].kind, half0 - margin * g.spacing);
            let what = if kind == "adm" { "∂γ" } else { "Ψ₄" };
            match most > 0.0 {
                true => format!("[[observe {}]] {kind}: the sphere of radius {rad} must lie {margin} cells inside the coarsest level (half-width {half0}), at most at {most}: nearer to its face there is no {what}, and it would be taken as zero", i + 1),
                false => format!("[[observe {}]] {kind}: the coarsest level ({} points a side) is too small for a sphere {margin} cells inside it", i + 1, g.points),
            }
        })
        .collect()
}

/// What no format of run file may have: spheres that leave the coarsest level, no radius at all, and shells of
/// `constraints` without a grid point.
pub(super) fn check(rf: &RunFile) -> Result<(), String> {
    let g = &rf.grid;
    for (i, rad, _) in spheres(rf) {
        // (one cell: the interpolation's)
        if !(rad > 0.0 && rad < limit(rf, 1.0)) {
            return Err(format!("[[observe {}]] {}: the sphere of radius {rad} does not lie inside the coarsest level (half-width {})", i + 1, rf.observe[i].kind, (g.points - 1) as f64 / 2.0 * g.spacing));
        }
    }
    for (i, o) in rf.observe.iter().enumerate() {
        if o.kind == "waves" && o.keys.get("radii").and_then(|v| v.as_array()).is_some_and(|a| a.is_empty()) {
            return Err(format!("[[observe {}]] waves: radii is empty: give at least one radius", i + 1));
        }
        // (with n points in cos θ and 2n in φ the products of two modes up to l_max are integrated exactly from
        // n = l_max + 1 on; with fewer the modes mix)
        let (least, why) = match o.kind.as_str() {
            "waves" => (super::key_usize(o, "l_max", 4) + 1, "the modes up to l_max would mix"),
            "psi4" => (3, "the modes l = 2 would mix"),
            _ => (1, "there would be no point"),
        };
        if let Some(n) = o.integer("n_theta").filter(|&n| n < least) {
            return Err(format!("[[observe {}]] {}: n_theta = {n} is too few points: at least {least}, or {why}", i + 1, o.kind));
        }
        if o.kind == "constraints" && !crate::spacetime::cosmology::run::is_cosmological(rf) {
            shell(rf, o).map_err(|e| format!("[[observe {}]] constraints: {e}", i + 1))?;
        }
    }
    Ok(())
}

/// The `constraints` shells whose given `r_out` reaches beyond the level's points, one message each for the run's log: the norm
/// is over the part inside, a cube where the shell is larger than the box.
pub(crate) fn cut_shells(rf: &RunFile) -> Vec<String> {
    let g = &rf.grid;
    let mut found = Vec::new();
    for (i, o) in rf.observe.iter().enumerate().filter(|(_, o)| o.kind == "constraints") {
        let l = o.integer("level").unwrap_or(g.levels).clamp(1, g.levels) - 1;
        // (stars: the shell is about the grid's centre, and on a level with a box per star none may lie there)
        if g.chains_from.is_some_and(|c| l >= c) && super::refined_fluid_run(rf) {
            let (r_out, half) = (key_f64(o, "r_out", 0.8 * half_of(rf, l)), half_of(rf, l) - 4.0 * g.spacing / (1u64 << l) as f64);
            let near = |c: &[f64; 3]| c.iter().map(|x| (x.abs() - half).max(0.0).powi(2)).sum::<f64>().sqrt() <= r_out;
            let stars = rf.initial_data.star_positions();
            if !stars.is_empty() && !stars.iter().any(near) {
                found.push(format!("[[observe {}]] constraints: the shell about the grid's centre holds no point of level {}, whose boxes are at the stars: H_rms and M_rms are not numbers (NaN) until a box reaches it; level = {} or less covers the centre", i + 1, l + 1, g.chains_from.unwrap_or(0)));
                continue;
            }
        }
        if let Some(r_out) = o.number("r_out")
            && g.adaptive.as_ref().is_none_or(|a| l < a.settings.from)
        {
            let ends = half_of(rf, l) - 4.0 * g.spacing / (1u64 << l) as f64;
            if r_out > ends * (1.0 + 1e-9) {
                found.push(format!("[[observe {}]] constraints: r_out = {r_out} reaches beyond the points of level {}, which end at {ends} from its box's centre: the norms cover the part inside only", i + 1, l + 1));
            }
        }
    }
    found
}

/// The half-width of a box of level `l` as laid out at the start.
fn half_of(rf: &RunFile, l: usize) -> f64 {
    let g = &rf.grid;
    let points = if g.chains_from.is_some_and(|c| l >= c) { g.chain_points } else { g.points_of_level(l) };
    (points - 1) as f64 / 2.0 * g.spacing / (1u64 << l) as f64
}

/// A shell without a grid point has no constraints to report.
fn shell(rf: &RunFile, o: &ObserveSpec) -> Result<(), String> {
    let g = &rf.grid;
    let l = o.integer("level").unwrap_or(g.levels).clamp(1, g.levels) - 1;
    let r_in = key_f64(o, "r_in", 0.0);
    if let Some(r_out) = o.number("r_out")
        && r_in >= r_out
    {
        return Err(format!("r_in = {r_in} and r_out = {r_out}: no point lies in this shell"));
    }
    // (the boxes of adaptive levels are only known at run time: a shell without points gives NaN there)
    if g.adaptive.as_ref().is_some_and(|a| l >= a.settings.from) {
        return Ok(());
    }
    let h = g.spacing / (1u64 << l) as f64;
    let half = half_of(rf, l);
    if o.number("r_out").is_none() && r_in >= 0.8 * half {
        return Err(format!("r_in = {r_in} is not below r_out, by default 0.8 of the half-width of level {} ({half}): give r_out, or a coarser level", l + 1));
    }
    // the constraints are taken four points inside the box; its corners are the points farthest out
    if r_in >= 3f64.sqrt() * (half - 4.0 * h) {
        return Err(format!("r_in = {r_in} lies outside level {} (half-width {half}): no point lies in this shell; choose a coarser level", l + 1));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use crate::run::runfile::parse;
    use crate::run::runner::{build, validate};

    /// 25 points at 0.4: half-width 4.8; levels 2 and 3 of half-width 2.4 and 1.2.
    const HOLE: &str = "format = 3\n[grid]\nspacing = 0.4\npoints = 25\nlevels = 3\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nmass = 1.0\nposition = [0.05, 0.05, 0.05]\n[gauge]\ninitial = \"pre-collapsed\"\n[evolution]\nt_end = 0.4\n[[observe]]\nevery = 0.2\n";

    /// Spheres too near the coarsest box's face, and shells without a point, are refused by name; the largest radius and
    /// the default ones are accepted.
    #[test]
    fn spheres_and_shells_outside_the_reach_are_refused() {
        let check = |keys: &str| parse(&format!("{HOLE}{keys}\n")).and_then(|rf| validate(&rf)).map_err(|e| e.to_string());
        for keys in [
            "kind = \"waves\"\nradii = [1.0, 2.4]",
            "kind = \"waves\"",
            "kind = \"waves\"\nl_max = 4\nn_theta = 5",
            "kind = \"psi4\"\nradius = 2.4",
            "kind = \"psi4\"",
            "kind = \"adm\"\nradius = 3.2",
            "kind = \"adm\"",
            "kind = \"constraints\"",
            "kind = \"constraints\"\nr_in = 0.5\nr_out = 0.9",
            "kind = \"constraints\"\nlevel = 1\nr_in = 3.0\nr_out = 9.0",
        ] {
            check(keys).unwrap_or_else(|e| panic!("{keys}: {e}"));
        }
        for (keys, says) in [
            ("kind = \"waves\"\nradii = [1.0, 2.5]", "waves: the sphere of radius 2.5"),
            ("kind = \"waves\"\nradii = [-1.0]", "waves: the sphere of radius -1"),
            ("kind = \"waves\"\nradii = []", "radii is empty"),
            ("kind = \"psi4\"\nradius = 3.5", "psi4: the sphere of radius 3.5"),
            ("kind = \"psi4\"\nradius = 0", "psi4: the sphere of radius 0"),
            ("kind = \"adm\"\nradius = 3.3", "adm: the sphere of radius 3.3"),
            ("kind = \"adm\"\nradius = 40.0", "adm: the sphere of radius 40"),
            ("kind = \"waves\"\nl_max = 4\nn_theta = 4", "waves: n_theta = 4 is too few points: at least 5"),
            ("kind = \"psi4\"\nn_theta = 2", "psi4: n_theta = 2"),
            ("kind = \"adm\"\nn_theta = 0", "adm: n_theta = 0"),
            ("kind = \"constraints\"\nr_in = 2.0\nr_out = 1.0", "no point lies in this shell"),
            ("kind = \"constraints\"\nr_in = 1.5\nr_out = 2.2", "lies outside level 3"),
            ("kind = \"constraints\"\nr_in = 1.0", "give r_out"),
        ] {
            let e = check(keys).expect_err(keys);
            assert!(e.contains("[[observe 1]]") && e.contains(says), "{keys}: {e}");
        }
        // a format-2 file is read as it was; its notes and its run's log say it. A sphere outside the grid is refused
        let two = |r: &str| format!("{HOLE}kind = \"adm\"\nradius = {r}\n").replace("format = 3", "format = 2").replace("initial = ", "initial_lapse = ");
        let rf = parse(&two("3.5")).unwrap();
        validate(&rf).unwrap();
        assert!(super::too_near(&rf)[0].contains("radius 3.5"));
        assert!(crate::run::runfile::notes(&two("3.5")).iter().any(|n| n.contains("radius 3.5")));
        let mut log = Vec::new();
        let dir = std::env::temp_dir().join(format!("nr_reach_{}", std::process::id()));
        crate::run::runner::run(&rf, "near", &dir, &[], |l| log.push(l.to_string())).unwrap();
        // a shell cut by its box is said too
        let cut = |r: &str| super::cut_shells(&parse(&format!("{HOLE}kind = \"constraints\"\nlevel = 1\nr_out = {r}\n")).unwrap());
        assert!(cut("3.2").is_empty() && cut("3.3")[0].contains("which end at 3.2"), "{:?}", cut("3.3"));
        // and one about the centre of two stars, on the level of their own boxes (it reported H = M = 0)
        let stars = |x: f64, level: usize| super::cut_shells(&parse(&format!("format = 3\n[grid]\nspacing = 1.0\npoints = 41\nlevels = 2\n[grid.chains]\nfrom = 1\npoints = 21\n[initial_data]\nkind = \"stars\"\n[[initial_data.star]]\nrho_c = 1.28e-3\nposition = [-{x:?}, 0.0, 0.0]\n[[initial_data.star]]\nrho_c = 1.28e-3\nposition = [{x:?}, 0.0, 0.0]\n[evolution]\nt_end = 1.0\n[[observe]]\nkind = \"constraints\"\nlevel = {level}\n")).unwrap());
        assert!(stars(10.0, 2)[0].contains("holds no point of level 2"), "{:?}", stars(10.0, 2));
        assert!(stars(10.0, 1).is_empty());
        assert!(log.iter().any(|l| l.contains("warning: [[observe 1]] adm: the sphere of radius 3.5")), "{log:?}");
        std::fs::remove_dir_all(&dir).ok();
        assert!(validate(&parse(&two("4.5")).unwrap()).is_err());
    }

    /// The level of a sphere of Ψ₄: the finest one with six cells to its face (it was three, where Ψ₄ is zero).
    #[test]
    fn a_sphere_is_taken_on_the_finest_level_that_holds_it() {
        let rf = parse(&format!("{HOLE}kind = \"waves\"\n")).unwrap();
        let r = build(&rf).unwrap();
        for (rad, l) in [(0.5, 2), (0.6, 2), (0.61, 1), (0.85, 1), (1.2, 1), (1.21, 0), (1.75, 0), (2.4, 0)] {
            assert_eq!(super::waves_level(&r, rad), l, "radius {rad}");
        }
    }
}
