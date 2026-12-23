//! Where the floor of χ acts ([`CHI_FLOOR`]): counted, so that a run can say it ([`FloorRecord`]).
//!
//! The right-hand sides (processor and kernels) and the metric of a star's fluid and of the Maxwell field use 10⁻⁶ where χ
//! is smaller. That is meant for the few points next to a puncture. Where χ falls for another reason, as in a universe
//! (χ = 1/a²), the evolution would no longer be that of the equations: a cosmological run's floor follows the expansion
//! ([`super::cosmology::CosmoGauge::chi_floor`]), and its fluid takes the same one.

use super::z4c::CHI_FLOOR;

/// The grid points at which the floor acts in one state.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FloorCount {
    /// Points with χ below the floor.
    pub points: usize,
    /// All points looked at (every box, its ghost points and the points a finer box covers included).
    pub of: usize,
    /// The smallest χ (values that are not finite do not count; infinite when there is none).
    pub smallest: f64,
    /// The floor in use.
    pub floor: f64,
}

impl FloorCount {
    pub const NONE: FloorCount = FloorCount { points: 0, of: 0, smallest: f64::INFINITY, floor: CHI_FLOOR };

    /// Of the values of χ, with the floor [`CHI_FLOOR`].
    pub fn of(chi: impl Iterator<Item = f64>) -> Self {
        Self::below(CHI_FLOOR, chi)
    }

    /// Of the values of χ, with another floor.
    pub fn below(floor: f64, chi: impl Iterator<Item = f64>) -> Self {
        chi.fold(FloorCount { floor, ..Self::NONE }, |c, x| FloorCount { points: c.points + (x < floor) as usize, of: c.of + 1, smallest: c.smallest.min(x), floor })
    }

    /// Together with another box's.
    pub fn and(self, o: Self) -> Self {
        FloorCount { points: self.points + o.points, of: self.of + o.of, smallest: self.smallest.min(o.smallest), floor: self.floor }
    }

    /// The line of the log, when the floor acts.
    pub fn warning(&self) -> Option<String> {
        (self.points > 0).then(|| {
            let floor = if self.floor == CHI_FLOOR { format!("{CHI_FLOOR:e}") } else { format!("{:.3e}", self.floor) };
            format!(
                "warning: chi is below {floor} at {} of {} grid points (smallest {:.3e}), and the evolution uses {floor} there; this is meant for the points next to a black hole's puncture, elsewhere the run no longer solves the equations",
                self.points, self.of, self.smallest
            )
        })
    }
}

/// The attribute of a run's output that holds the [`FloorRecord`]; absent when the floor never acted.
pub const CHI_FLOOR_ATTR: &str = "chi_floor";

/// What a run has seen of the floor: looked at when an observer is due, at the start and at the end.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FloorRecord {
    /// When it was first seen to act.
    pub first: f64,
    /// The most points at one time, of how many, and that time.
    pub most: usize,
    pub of: usize,
    pub most_at: f64,
    /// The smallest χ, and when.
    pub smallest: f64,
    pub smallest_at: f64,
    /// The floor when it was first seen to act.
    pub floor: f64,
}

impl FloorRecord {
    /// `record` with the state at time `t`; the same state seen twice changes nothing.
    pub fn with(record: Option<Self>, t: f64, c: &FloorCount) -> Option<Self> {
        if c.points == 0 {
            return record;
        }
        let mut r = record.unwrap_or(Self { first: t, most: c.points, of: c.of, most_at: t, smallest: c.smallest, smallest_at: t, floor: c.floor });
        if c.points > r.most {
            (r.most, r.of, r.most_at) = (c.points, c.of, t);
        }
        if c.smallest < r.smallest {
            (r.smallest, r.smallest_at) = (c.smallest, t);
        }
        Some(r)
    }

    /// The text of the attribute; [`Self::parse`] reads it back exactly.
    pub fn text(&self) -> String {
        format!(
            "floor {:e}; first at t = {:?}; most {} of {} points at t = {:?}; smallest chi {:?} at t = {:?}",
            self.floor, self.first, self.most, self.of, self.most_at, self.smallest, self.smallest_at
        )
    }

    pub fn parse(text: &str) -> Option<Self> {
        let p: Vec<&str> = text.split("; ").collect();
        let [floor, first, most, smallest] = p[..] else { return None };
        let (points, rest) = most.strip_prefix("most ")?.split_once(" of ")?;
        let (of, most_at) = rest.split_once(" points at t = ")?;
        let (chi, chi_at) = smallest.strip_prefix("smallest chi ")?.split_once(" at t = ")?;
        Some(Self {
            first: first.strip_prefix("first at t = ")?.parse().ok()?,
            most: points.parse().ok()?,
            of: of.parse().ok()?,
            most_at: most_at.parse().ok()?,
            smallest: chi.parse().ok()?,
            smallest_at: chi_at.parse().ok()?,
            floor: floor.strip_prefix("floor ")?.parse().ok()?,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_count_is_of_the_points_the_right_hand_side_changes() {
        let c = FloorCount::of([1.0, CHI_FLOOR, 0.5 * CHI_FLOOR, -1e-9, f64::NAN].into_iter());
        assert_eq!(c, FloorCount { points: 2, of: 5, smallest: -1e-9, floor: CHI_FLOOR });
        assert_eq!(c.and(FloorCount::of([2.0].into_iter())), FloorCount { points: 2, of: 6, smallest: -1e-9, floor: CHI_FLOOR });
        assert!(c.warning().unwrap().contains("2 of 5"));
        assert!(FloorCount::of([CHI_FLOOR].into_iter()).warning().is_none());
    }

    #[test]
    fn the_record_keeps_the_first_the_most_and_the_smallest_and_reads_back() {
        let floor = 1e-6 / (1500.3f64 * 1500.3);
        let at = |points, smallest| FloorCount { points, of: 10, smallest, floor };
        let none = FloorRecord::with(None, 0.0, &at(0, 1.0));
        assert!(none.is_none());
        let mut r = none;
        for (t, c) in [(0.1, at(1, 9e-7)), (0.2, at(4, 3e-7)), (0.30000000000000004, at(2, 1e-300)), (0.4, at(0, 1.0))] {
            r = FloorRecord::with(r, t, &c);
            assert_eq!(FloorRecord::with(r, t, &c), r, "the same state twice");
        }
        let r = r.unwrap();
        assert_eq!(r, FloorRecord { first: 0.1, most: 4, of: 10, most_at: 0.2, smallest: 1e-300, smallest_at: 0.30000000000000004, floor });
        assert_eq!(FloorRecord::parse(&r.text()), Some(r), "{}", r.text());
        assert_eq!(FloorRecord::parse("something else"), None);
    }
}
