//! A black hole of mass 1 whose horizon (radius 0.5 at the start) nearly fills the finest of three boxes, or does not fit it: used on the processor and
//! on a card.

/// The finest box's half-width is this many times 0.5: the horizon fits, a sphere 1.3 times as large does not (it needs three cells to the faces).
pub const TIGHT: f64 = 1.42;
/// The horizon does not fit.
pub const TOO_SMALL: f64 = 1.12;

/// The hole on boxes of which the finest has a half-width of `size` × 0.5, for two steps.
pub fn hole(size: f64, device: &str, observers: &str) -> String {
    let spacing = 4.0 * size * 0.5 / 16.0;
    format!("format = 4\ndefaults = \"0.16\"\nsystem = \"vacuum\"\n[grid]\nspacing = {spacing:?}\npoints = 33\nlevels = 3\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nbare_mass = 1.0\nposition = [0.013, 0.011, 0.012]\n[gauge]\ninitial = \"pre_collapsed\"\neta = 2.0\n[evolution]\nt_end = {:?}\n[evolution.damping]\nkappa1 = 0.02\n[device]\nkind = \"{device}\"\n{observers}", 0.5 * spacing)
}

/// An output at the start and after each step. The first search starts inside the horizon, at 0.39, where the finest box has room.
pub fn observer(size: f64, keys: &str) -> String {
    format!("[[observe]]\nkind = \"horizon\"\nevery = {:?}\nr0 = 0.3\n{keys}", size * 0.5 / 16.0)
}
