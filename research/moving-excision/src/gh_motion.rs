//! Stage S3 in motion (docs/plan_shells_s3_motion.md): what a run of `crate::gh_shell` with a moving hole needs besides the equations: the horizon with its mass
//! and place, and the saved state; and the tests F1b to F1e.

use crate::gh_shell::{rebuild_q, Cure, Sim, G, NE, U};
use numerical_relativity::analysis::horizon::{ellipsoid_coefficients, find_horizon_from, HorizonSettings};
use numerical_relativity::spacetime::gh::equations::adm;
use numerical_relativity::spacetime::z4c_grid::{Z4cBoundary, Z4cGrid};
use rayon::prelude::*;
use std::io::{Error, Read, Result, Write};

/// Mass and place of the horizon, from the shell alone.
#[derive(Clone, Copy, Debug)]
pub struct Found {
    /// Irreducible mass, and the same over the exact one.
    pub mass: f64,
    pub ratio: f64,
    /// The centroid's distance from where the exact hole is, as a vector in the box's frame.
    pub place: [f64; 3],
}

impl Sim {
    /// The apparent horizon by the solver's finder (Newton's method, harmonics to l = 8): γ_ij and K_ij at the shell's points, interpolated to a
    /// small grid of spacing M/24 around the hole.
    pub fn horizon(&self) -> Option<Found> {
        let (m, na, nr) = (self.m, self.na, self.nr);
        let ok = |a: usize| (G..G + na).contains(&a);
        let mut f: Vec<[f64; 16]> = (0..self.su.len())
            .into_par_iter()
            .map(|q| {
                let (_, i, a, b) = self.sinv(q);
                let mut o = [f64::NAN; 16];
                if ok(a) && ok(b) && (G..=G + nr).contains(&i) {
                    let (mut u, mut d, _, _) = self.shell_point(&self.su, q);
                    if self.p.cure == Cure::W2 {
                        rebuild_q(&mut u, &mut d);
                    }
                    let (g, k, al, be) = adm(&u, &d);
                    o[..6].copy_from_slice(&g);
                    o[6..12].copy_from_slice(&k);
                    o[12] = al;
                    o[13..].copy_from_slice(&be);
                }
                o
            })
            .collect();
        self.fill_angular(&mut f, G, G + nr + 1);
        let [pole, side] = self.mv.horizon();
        let h = 1.0 / 24.0;
        let (lo, hi) = ((pole - 0.4).max(self.p.r_in), (side + 0.4).min(self.p.r_out));
        let mut z = Z4cGrid::new(2 * ((side + 0.5) / h).ceil() as usize + 1, h, Z4cBoundary::Sommerfeld);
        z.fill_from_adm(|x| {
            let y = self.rest(x, 0.0);
            let r = (y[0] * y[0] + y[1] * y[1] + y[2] * y[2]).sqrt();
            if !(lo..=hi).contains(&r) {
                return ([1.0, 0.0, 0.0, 1.0, 0.0, 1.0], [0.0; 6], 1.0, [0.0; 3]);
            }
            let v = Sim::interp(&f, &self.shell_source(0, y), [m * m, m], &[1.0; 16]);
            (v[..6].try_into().unwrap(), v[6..12].try_into().unwrap(), v[12], v[13..].try_into().unwrap())
        });
        let s = HorizonSettings { l_max: 8, n_theta: 18, ..Default::default() };
        let start = ellipsoid_coefficients([1.0, 0.0, 0.0], 1.02 * side / self.mv.gamma, 1.02 * 0.5 * (side + pole), s.l_max, s.n_theta);
        let f = find_horizon_from(&z, [0.0; 3], start, &s)?;
        Some(Found { mass: f.irreducible_mass, ratio: f.irreducible_mass / self.mv.irreducible_mass(), place: f.centroid() })
    }

    /// Everything that changes in a run. The rest is made by `Sim::new` from the same parameters.
    pub fn save(&self, w: &mut impl Write) -> Result<()> {
        let id = format!("{:?}", self.p);
        for x in [id.len(), self.steps, self.win as usize, self.released_total, self.su.len(), self.cu.len()] {
            w.write_all(&(x as u64).to_le_bytes())?;
        }
        w.write_all(id.as_bytes())?;
        for v in [&self.su, &self.cu] {
            for c in v.chunks(4096) {
                let b: Vec<u8> = c.iter().flatten().flat_map(|x| x.to_le_bytes()).collect();
                w.write_all(&b)?;
            }
        }
        Ok(())
    }

    /// Goes on from a saved state; refuses one of another run.
    pub fn load(&mut self, r: &mut impl Read) -> Result<()> {
        let mut head = [0usize; 6];
        for x in &mut head {
            let mut b = [0u8; 8];
            r.read_exact(&mut b)?;
            *x = u64::from_le_bytes(b) as usize;
        }
        let want = format!("{:?}", self.p);
        if head[0] != want.len() || head[4] != self.su.len() || head[5] != self.cu.len() {
            return Err(Error::other("the saved state belongs to another run"));
        }
        let mut id = vec![0u8; head[0]];
        r.read_exact(&mut id)?;
        if id != want.as_bytes() {
            return Err(Error::other("the saved state belongs to another run"));
        }
        for v in [&mut self.su, &mut self.cu] {
            let mut b = vec![0u8; 4096 * NE * 8];
            for c in v.chunks_mut(4096) {
                let b = &mut b[..c.len() * NE * 8];
                r.read_exact(b)?;
                for (x, b) in c.iter_mut().flatten().zip(b.chunks_exact(8)) {
                    *x = f64::from_le_bytes(b.try_into().unwrap());
                }
            }
        }
        self.steps = head[1];
        self.t = self.steps as f64 * self.dt;
        self.win = head[2] as i64;
        self.divide(None);
        self.released_total = head[3];
        self.locate_ghosts(self.t);
        Ok(())
    }

    /// Every bit of the evolved points and ghosts of both grids, in order.
    pub fn bits(&self) -> Vec<[u64; NE]> {
        let b = |u: &U| u.map(f64::to_bits);
        self.su.iter().map(b).chain(self.cu.iter().zip(&self.kind).filter(|(_, k)| **k != 0).map(|(u, _)| b(u))).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::exact::Hole;
    use crate::gh_shell::{Params, EVOLVED, PAR};

    /// M/8 in a smaller box. At v = 0.5 the contracted overlap is too thin for M/8 and the program stops: M/12 there.
    fn small(hole: Hole, v: f64, cure: Cure) -> Params {
        let mut p = Params::moving(hole, v, cure, if v < 0.4 { 8 } else { 12 }, true);
        (p.half, p.sponge_w) = (4.0, 1.0);
        p
    }

    /// F1b: all the work of the motion at speed 0 gives the bits of the program at rest.
    #[test]
    fn f1b_speed_zero() {
        for cure in [Cure::W1, Cure::W2] {
            let p = small(Hole::KerrSchild(0.7), 0.0, cure);
            let (mut a, mut b) = (Sim::new(Params { motion: false, ..p.clone() }), Sim::new(p));
            for _ in 0..6 {
                a.step();
                b.step();
            }
            assert!(a.bits() == b.bits(), "{cure:?}");
            let (x, y) = (a.diag(), b.diag());
            assert!(x.metric.to_bits() == y.metric.to_bits() && x.constraint.to_bits() == y.constraint.to_bits() && x.edge.to_bits() == y.edge.to_bits());
            println!("{cure:?}: {} numbers equal after 6 steps; {x:?}", 20 * a.bits().len());
        }
    }

    /// F1c: the right-hand side on the exact moving solution, at a time when the hole stands inside a cell.
    #[test]
    #[ignore = "some minutes; run with --ignored --nocapture"]
    fn f1c_right_hand_side() {
        let ns = [12usize, 16, 20];
        for cure in [Cure::W2, Cure::W1] {
            for (hole, v, r_min) in [(Hole::KerrSchild(0.7), 0.5, 1.8), (Hole::KerrSchild(0.7), 0.1, 1.8), (Hole::Harmonic, 0.1, 1.1), (Hole::Harmonic, 0.5, 1.1)] {
                let r: Vec<_> = ns
                    .iter()
                    .map(|&n| {
                        let mut p = Params::moving(hole, v, cure, n, true);
                        p.half = 4.0;
                        let mut s = Sim::new(p);
                        s.set_exact(2 * n + 3);
                        s.residual(r_min)
                    })
                    .collect();
                for (g, (name, least)) in [("shell", 3.5), ("box", 3.5), ("box beside ghosts", 3.0)].into_iter().enumerate() {
                    for (k, what) in ["rms", "max"].into_iter().enumerate() {
                        let e: Vec<f64> = r.iter().map(|r| r[g][k]).collect();
                        let end = (e[0] / e[2]).ln() / (ns[2] as f64 / ns[0] as f64).ln();
                        println!("{cure:?} {hole:?} v {v} {name} {what}: {} order {end:.2}", e.iter().map(|x| format!("{x:.3e}")).collect::<Vec<_>>().join(", "));
                        assert!(k == 1 || end >= least, "order {end}");
                    }
                }
            }
        }
    }

    /// F1d: a released point carries the shell's value at the new time, bit for bit; the window moves; and the error stays that of the scheme.
    #[test]
    fn f1d_released_points() {
        for (hole, cure) in [(Hole::KerrSchild(0.7), Cure::W2), (Hole::Harmonic, Cure::W2)] {
            let mut s = Sim::new(small(hole, 0.3, cure));
            let (mut count, mut worst) = (0, 0.0f64);
            for _ in 0..16 {
                s.step();
                for &q in &s.released {
                    assert!(s.kind[q] == EVOLVED);
                    let x = s.cpos(q);
                    let v = Sim::interp(&s.su, &s.shell_source(q, s.rest(x, s.centre(s.t))), [s.m * s.m, s.m], &PAR);
                    let e = s.cart_state(q, s.t);
                    for f in 0..NE {
                        assert!(v[f].to_bits() == s.cu[q][f].to_bits(), "field {f}");
                        worst = worst.max((v[f] - e[f]).abs());
                    }
                }
                count += s.released.len();
            }
            let d = s.diag();
            println!("{hole:?}: released {count}, window moved {}, largest error at release {worst:.2e}; {d:?}", s.win);
            assert!(count > 100 && s.win == 1 && worst < 0.1 && d.metric < 1e-2 && d.edge > 0.05, "{d:?}");
        }
    }

    /// F1e: a run that is saved and resumed gives the bits of one that is not.
    #[test]
    fn f1e_resume() {
        let p = small(Hole::KerrSchild(0.7), 0.5, Cure::W2);
        let mut a = Sim::new(p.clone());
        (0..7).for_each(|_| a.step());
        let mut file = Vec::new();
        a.save(&mut file).unwrap();
        (0..9).for_each(|_| a.step());
        let mut b = Sim::new(p.clone());
        b.load(&mut &file[..]).unwrap();
        (0..9).for_each(|_| b.step());
        assert!(a.win == 2 && a.bits() == b.bits() && a.released_total == b.released_total);
        assert!(Sim::new(Params { v: 0.3, ..p }).load(&mut &file[..]).is_err());
    }

    /// The horizon of the exact data: mass and place.
    #[test]
    fn horizon_of_the_exact_data() {
        for (hole, v) in [(Hole::Harmonic, 0.1), (Hole::KerrSchild(0.7), 0.0), (Hole::KerrSchild(0.7), 0.5)] {
            let s = Sim::new(Params::moving(hole, v, Cure::W2, 12, false));
            let t = std::time::Instant::now();
            let f = s.horizon().expect("no horizon");
            println!("{hole:?} v {v}: {f:?} in {:.1} s", t.elapsed().as_secs_f64());
            assert!((f.ratio - 1.0).abs() < 1e-3 && f.place.iter().all(|x| x.abs() < 1e-3));
        }
    }
}
