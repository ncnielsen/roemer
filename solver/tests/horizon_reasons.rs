//! Why the horizon finder found nothing (`NoHorizon`).

use numerical_relativity::analysis::horizon::{search_horizon, HorizonSettings, NoHorizon};
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};

/// A sphere in flat space shrinks to nothing; one larger than the grid does not fit.
#[test]
fn the_finder_says_why_there_is_no_horizon() {
    let mut z = Z4cGrid::new(33, 0.25, Z4cBoundary::Sommerfeld);
    z.fill_from_adm(|_| ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]));
    let why = |r0: f64, max_iter: usize| search_horizon(&z, [0.0; 3], r0, &HorizonSettings { max_iter, step: 0.1, ..Default::default() }).unwrap_err();
    assert_eq!(why(3.9, 2000), NoHorizon::StartOutside);
    let (shrunk, few) = (why(2.0, 2000), why(2.0, 1));
    println!("{shrunk}; {few}");
    assert!(shrunk == NoHorizon::Collapsed && few == NoHorizon::NotConverged);
}
