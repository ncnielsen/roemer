//! Moving-excision research project (roadmap item 2n-b), stages 2a–2c: the model problem that decides the route by test — a massless
//! scalar field on a fixed Kerr–Schild hole (a = 0.7), at rest and moving, with excision closures E1 (normal-direction
//! ghost fill), E3 (buffered staircase), E4 (true-normal fill), E5 and E5h (copies along the null direction) and the
//! fill F3' of uncovered points. Own code of the research project; not part of the solver.

pub mod exact;
pub mod gh_motion;
pub mod gh_shell;
pub mod kerr;
pub mod shell;
pub mod sim;
pub mod stencils;
