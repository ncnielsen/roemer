//! The `horizon` observer of stars: the horizon of a collapse, searched from the last one found (else from `r0`), with the rest mass outside
//! its mean radius. On refinement boxes it is searched about the centroid of the last one found, and more often once the lapse there has
//! fallen ([`horizon_cadence`]). What it has found lies in [`crate::run::Shared`], where the excision and the moving boxes read it.

use crate::analysis::horizon::HorizonSettings;
use crate::analysis::sampler::Place;
use crate::run::horizon_marks::{look_at, ReadFrom};
use crate::run::horizon_search::{find, report, Before};
use crate::run::observer::{ObserveCx, StepObserver};
use crate::run::runfile::ObserveSpec;
use crate::run::runner::key_usize;
use crate::run::runner::refined_fluid::{horizon_cadence, HORIZON_CENTRES};

pub(super) const COLUMNS: &[&str] = &["t", "M_irr", "mean_radius", "residual", "rest_mass_outside"];

pub(super) struct Horizon {
    spec: ObserveSpec,
    /// Whether the search follows the horizon (on refinement boxes); else it stays about the grid's centre.
    follows: bool,
    dt: f64,
}

impl Horizon {
    pub fn new(o: &ObserveSpec, follows: bool, dt: f64) -> Self {
        Self { spec: o.clone(), follows, dt }
    }
}

impl StepObserver for Horizon {
    fn observe(&mut self, cx: &mut ObserveCx) -> crate::Result<Option<Vec<f64>>> {
        let (o, boxes, i) = (&self.spec, cx.view.boxes(), cx.index);
        let centre = if self.follows { cx.shared.horizon_centre[i] } else { boxes.centre };
        let place = match o.integer("level") {
            Some(k) => *boxes.at(k.clamp(1, boxes.levels()) - 1, centre),
            None => *boxes.finest_at(centre),
        };
        // (this box, and the coarser levels' to say which would do for a horizon that does not fit)
        let places: Vec<Place> = std::iter::once(place).chain((0..place.level).rev().map(|l| *boxes.at(l, centre))).collect();
        let l_max = key_usize(o, "l_max", 4);
        let hs = HorizonSettings { l_max, n_theta: 2 * l_max + 2, tol: 1e-7, ..Default::default() };
        let (last, first) = (cx.shared.horizon_r[i], o.number_or_default("r0"));
        let r0 = if last > 0.0 { last } else { first };
        let before = Before::of(cx, last, None);
        let h = match find(&place, centre, (r0, first), &before, &hs) {
            Ok(h) => h,
            Err(why) => {
                report(cx, &places, why, &before, r0, false, |p| find(p, centre, (r0, first), &Before::default(), &hs).ok());
                return Ok(Some(vec![cx.t, f64::NAN, f64::NAN, f64::NAN, f64::NAN]));
            }
        };
        look_at(cx, &h, &ReadFrom { level: place.level + 1, finest: boxes.levels(), spacing: place.grid.h() });
        cx.shared.horizon_r[i] = h.mean_radius;
        let mut about = centre;
        if self.follows {
            let c = h.centroid();
            about = std::array::from_fn(|a| place.origin[a] + c[a]);
            cx.shared.horizon_centre[i] = about;
            cx.out.set_attr(HORIZON_CENTRES, &cx.shared.horizon_centre.iter().map(|c| format!("{:?} {:?} {:?}", c[0], c[1], c[2])).collect::<Vec<_>>().join("; "));
        }
        Ok(Some(vec![cx.t, h.irreducible_mass, h.mean_radius, h.max_expansion, boxes.stars().rest_mass_outside(about, h.mean_radius)]))
    }
    fn next_after(&self, next: f64, cx: &ObserveCx) -> f64 {
        // a collapse under way (the lapse at the centre below `fast_below_lapse`): the next search after
        // `fast_every` instead of `every`, so that the horizon is found, and the fluid inside it excised, soon after
        // it forms
        if !self.follows {
            return next;
        }
        let (fast_lapse, fast_every) = horizon_cadence(&self.spec, self.dt);
        if fast_lapse > 0.0 && cx.view.boxes().stars().lapse_at(cx.shared.horizon_centre[cx.index]) < fast_lapse { next.min(cx.t + fast_every) } else { next }
    }
    fn carry_key(&self) -> Option<String> {
        self.follows.then(|| "horizon".to_string())
    }
}
