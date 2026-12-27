//! Quantities on spheres, computed only at the grid points that the spheres need, against the whole box as it was computed before: the same bits.

use super::*;
use crate::analysis::psi4::{psi4_on, sample_psi4};
use crate::analysis::sphere::max_sphere_radius;

fn inverse_of(g: &[f64; 6]) -> ([f64; 6], f64) {
    let [xx, xy, xz, yy, yz, zz] = *g;
    let det = xx * (yy * zz - yz * yz) - xy * (xy * zz - yz * xz) + xz * (xy * yz - yy * xz);
    ([(yy * zz - yz * yz) / det, (xz * yz - xy * zz) / det, (xy * yz - xz * yy) / det, (xx * zz - xz * xz) / det, (xy * xz - xx * yz) / det, (xx * yy - xy * xy) / det], det)
}

impl Z4cGrid {
    fn adm_mass_before(&self, radius: f64, n_theta: usize) -> f64 {
        let n = self.cube();
        let inner = self.interior();
        let (lo, hi) = (inner.start, inner.end);
        let mut v = vec![0.0; n * n * n * 3];
        v.par_chunks_mut(n * n * 3).enumerate().for_each(|(ix, slab)| {
            if ix < lo || ix >= hi {
                return;
            }
            for iy in lo..hi {
                for iz in lo..hi {
                    let b = self.base(ix, iy, iz);
                    let chi = self.data[b + Z_CHI];
                    // ∂_kγ_ij = ∂_kγ̃_ij/χ − γ̃_ij ∂_kχ/χ²
                    let mut dg = [[0.0; 6]; 3];
                    for k in 0..3 {
                        let dchi = self.d1(ix, iy, iz, k, Z_CHI);
                        for c in 0..6 {
                            dg[k][c] = self.d1(ix, iy, iz, k, Z_GT + c) / chi - self.data[b + Z_GT + c] * dchi / (chi * chi);
                        }
                    }
                    let o = (iy * n + iz) * 3;
                    for i in 0..3 {
                        let mut s = 0.0;
                        for j in 0..3 {
                            s += dg[j][sym6(i, j)] - dg[i][sym6(j, j)];
                        }
                        slab[o + i] = s;
                    }
                }
            }
        });
        let sphere = crate::analysis::sphere::SphereQuadrature::new(radius, n_theta);
        let mut m = 0.0;
        for q in &sphere.nodes {
            let mut flux = 0.0;
            for i in 0..3 {
                let vi = crate::analysis::sphere::interpolate(&v, n, self.h, 3, i, q.x).expect("sphere outside the grid");
                flux += vi * q.x[i] / radius;
            }
            m += q.weight * flux;
        }
        m * radius * radius / (16.0 * std::f64::consts::PI)
    }

    fn adm_angular_momentum_z_before(&self, radius: f64, n_theta: usize) -> f64 {
        let n = self.cube();
        let pts: Vec<f64> = (0..n).map(|i| self.coord(i)).collect();
        let f: Vec<f64> = (0..n * n * n)
            .into_par_iter()
            .map(|p| {
                let (ix, iy, iz) = (p / (n * n), (p / n) % n, p % n);
                let x = [pts[ix], pts[iy], pts[iz]];
                let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
                if r == 0.0 {
                    return 0.0;
                }
                let b = p * self.stride;
                let u = &self.data[b..b + F];
                let chi = u[Z_CHI];
                let ktr = u[Z_KHAT] + 2.0 * u[Z_THETA];
                let phi = [-x[1], x[0], 0.0];
                let mut s = 0.0;
                for i in 0..3 {
                    for j in 0..3 {
                        let c = sym6(i, j);
                        let gamma = u[Z_GT + c] / chi;
                        let k = u[Z_AT + c] / chi + gamma * ktr / 3.0;
                        s += (k - ktr * gamma) * phi[i] * x[j] / r;
                    }
                }
                s
            })
            .collect();
        let sphere = crate::analysis::sphere::SphereQuadrature::new(radius, n_theta);
        let integral = sphere.integrate_field(&f, n, self.h, 1, 0).expect("sphere outside the grid");
        integral * radius * radius / (8.0 * std::f64::consts::PI)
    }

    fn komar_angular_momentum_z_before(&self, radius: f64, n_theta: usize) -> f64 {
        let n = self.cube();
        let pts: Vec<f64> = (0..n).map(|i| self.coord(i)).collect();
        let shell = 4.0 * self.h;
        let f: Vec<f64> = (0..n * n * n)
            .into_par_iter()
            .map(|p| {
                let (ix, iy, iz) = (p / (n * n), (p / n) % n, p % n);
                let x = [pts[ix], pts[iy], pts[iz]];
                let r = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
                if r == 0.0 || (r - radius).abs() > shell {
                    return 0.0;
                }
                let (_, ginv, k, _, sqrtg) = self.adm_point(ix, iy, iz);
                let phi = [-x[1], x[0], 0.0];
                let mut s = 0.0;
                for i in 0..3 {
                    for j in 0..3 {
                        for l in 0..3 {
                            s += k[sym6(i, j)] * ginv[sym6(j, l)] * phi[i] * x[l] / r;
                        }
                    }
                }
                sqrtg * s
            })
            .collect();
        let sphere = crate::analysis::sphere::SphereQuadrature::new(radius, n_theta);
        let integral = sphere.integrate_field(&f, n, self.h, 1, 0).expect("sphere outside the grid");
        integral * radius * radius / (8.0 * std::f64::consts::PI)
    }

    fn adm_mass_far_before(&self, radius: f64, n_theta: usize, far: &[f64; 6]) -> f64 {
        let n = self.cube();
        let inner = self.interior();
        let (lo, hi) = (inner.start, inner.end);
        let (fi, det) = inverse_of(far);
        let mut v = vec![0.0; n * n * n * 3];
        v.par_chunks_mut(n * n * 3).enumerate().for_each(|(ix, slab)| {
            if ix < lo || ix >= hi {
                return;
            }
            for iy in lo..hi {
                for iz in lo..hi {
                    let b = self.base(ix, iy, iz);
                    let chi = self.data[b + Z_CHI];
                    // ∂_kγ_ij = ∂_kγ̃_ij/χ − γ̃_ij ∂_kχ/χ²
                    let mut dg = [[0.0; 6]; 3];
                    for (k, dk) in dg.iter_mut().enumerate() {
                        let dchi = self.d1(ix, iy, iz, k, Z_CHI);
                        for (c, d) in dk.iter_mut().enumerate() {
                            *d = self.d1(ix, iy, iz, k, Z_GT + c) / chi - self.data[b + Z_GT + c] * dchi / (chi * chi);
                        }
                    }
                    // w_i = f^jl (∂_jγ_il − ∂_iγ_jl), then its index raised with f
                    let w: [f64; 3] = std::array::from_fn(|i| {
                        let mut s = 0.0;
                        for j in 0..3 {
                            for l in 0..3 {
                                s += fi[sym6(j, l)] * (dg[j][sym6(i, l)] - dg[i][sym6(j, l)]);
                            }
                        }
                        s
                    });
                    let o = (iy * n + iz) * 3;
                    for k in 0..3 {
                        slab[o + k] = (0..3).map(|i| fi[sym6(i, k)] * w[i]).sum();
                    }
                }
            }
        });
        let sphere = crate::analysis::sphere::SphereQuadrature::new(radius, n_theta);
        let mut m = 0.0;
        for q in &sphere.nodes {
            let mut flux = 0.0;
            for k in 0..3 {
                flux += crate::analysis::sphere::interpolate(&v, n, self.h, 3, k, q.x).expect("sphere outside the grid") * q.x[k] / radius;
            }
            m += q.weight * flux;
        }
        m * radius * radius * det.sqrt() / (16.0 * std::f64::consts::PI)
    }
}

/// Numbers from 0 to 1, always the same ones.
fn numbers() -> impl FnMut() -> f64 {
    let mut x = 0x2545_f491_4f6c_dd1du64;
    move || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        (x >> 11) as f64 / (1u64 << 53) as f64
    }
}

fn grid(n: usize, h: f64, boundary: Z4cBoundary, random: &mut impl FnMut() -> f64) -> Z4cGrid {
    let mut g = Z4cGrid::new(n, h, boundary);
    for u in g.raw_mut().chunks_mut(F) {
        u.iter_mut().for_each(|u| *u = 0.2 * random() - 0.1);
        for diagonal in [Z_GT, Z_GT + 3, Z_GT + 5] {
            u[diagonal] += 1.0;
        }
        u[Z_CHI] = 0.1 + 0.8 * random();
    }
    g
}

#[test]
fn spheres_have_the_bits_of_the_whole_box() {
    let mut random = numbers();
    let (mut spheres, mut values, mut differ) = (0, 0, 0);
    for (n, boundary) in [(17, Z4cBoundary::Sommerfeld), (16, Z4cBoundary::Periodic), (33, Z4cBoundary::Sommerfeld), (LANES + 17, Z4cBoundary::Sommerfeld), (40, Z4cBoundary::Periodic)] {
        let h = 0.1 + random();
        let g = grid(n, h, boundary, &mut random);
        let w = g.weyl_fields();
        for round in 0..8 {
            // three at a time, the largest that fits among them
            let largest = max_sphere_radius(n, h) * (1.0 - 1e-12);
            let on: Vec<_> = (0..3).map(|k| SphereQuadrature::new(if round + k == 0 { largest } else { largest * (0.02 + 0.98 * random()) }, 1 + (random() * 30.0) as usize)).collect();
            spheres += on.len();
            for (s, new) in on.iter().zip(psi4_on(&g, &on)) {
                let (r, rings) = (s.radius, s.n_theta);
                let far = [1.1 + random(), 0.1, -0.2, 1.3, 0.05, 0.9];
                let new = new.into_iter().flatten().chain([g.adm_mass(r, rings), g.adm_angular_momentum_z(r, rings), g.komar_angular_momentum_z(r, rings), g.adm_mass_far(r, rings, &far)]);
                let old = sample_psi4(&w, g.metric_fields(), n, h, s).into_iter().flatten();
                let old = old.chain([g.adm_mass_before(r, rings), g.adm_angular_momentum_z_before(r, rings), g.komar_angular_momentum_z_before(r, rings), g.adm_mass_far_before(r, rings, &far)]);
                for (a, b) in old.zip(new) {
                    values += 1;
                    differ += usize::from(a.to_bits() != b.to_bits());
                }
            }
        }
    }
    println!("{spheres} spheres: {differ} of {values} values differ");
    assert!(differ == 0 && spheres >= 100);
}

#[test]
#[should_panic(expected = "sphere outside the grid")]
fn a_sphere_that_does_not_fit_is_refused() {
    let g = grid(17, 0.5, Z4cBoundary::Sommerfeld, &mut numbers());
    psi4_on(&g, &[SphereQuadrature::new(max_sphere_radius(17, 0.5) * 1.05, 12)]);
}

/// Milliseconds of processor time of all threads of this program so far.
fn processor_time() -> f64 {
    let ns = |t: std::io::Result<std::fs::DirEntry>| std::fs::read_to_string(t.unwrap().path().join("schedstat")).unwrap().split(' ').next().unwrap().parse::<f64>().unwrap();
    std::fs::read_dir("/proc/self/task").unwrap().map(ns).sum::<f64>() / 1e6
}

/// Processor time of one observation, the whole box and the spheres in turns.
#[test]
#[ignore = "a measurement: run it alone, with RAYON_NUM_THREADS=2"]
fn the_time_of_spheres() {
    use std::hint::black_box;
    const REPEAT: usize = 4;
    for n in [33usize, 65, 97] {
        let g = grid(n, 0.5, Z4cBoundary::Sommerfeld, &mut numbers());
        let half = 0.25 * (n - 1) as f64;
        for rings in [12, 24, 48] {
            let on = |k: usize| (0..k).map(|k| SphereQuadrature::new((half - 4.0) * (1.0 - 0.15 * k as f64), rings)).collect::<Vec<_>>();
            let r = half - 4.0;
            let before = |s: &[SphereQuadrature]| {
                let w = g.weyl_fields();
                s.iter().map(|s| sample_psi4(&w, g.metric_fields(), n, 0.5, s)).collect::<Vec<_>>()
            };
            let (one, five) = (on(1), on(5));
            let kinds: [(&str, Box<dyn Fn() + '_>, Box<dyn Fn() + '_>); 4] = [
                ("weyl_fields", Box::new(|| { black_box(g.weyl_fields()); }), Box::new(|| { black_box(g.weyl_fields()); })),
                ("one sphere", Box::new(|| { black_box(before(&one)); }), Box::new(|| { black_box(psi4_on(&g, &one)); })),
                ("five spheres", Box::new(|| { black_box(before(&five)); }), Box::new(|| { black_box(psi4_on(&g, &five)); })),
                ("adm", Box::new(|| { black_box([g.adm_mass_before(r, rings), g.adm_angular_momentum_z_before(r, rings)]); }), Box::new(|| { black_box([g.adm_mass(r, rings), g.adm_angular_momentum_z(r, rings)]); })),
            ];
            for (name, old, new) in &kinds {
                let time = |f: &dyn Fn()| {
                    let t = processor_time();
                    (0..REPEAT).for_each(|_| f());
                    (processor_time() - t) / REPEAT as f64
                };
                let mut pairs: Vec<[f64; 2]> = (0..15).map(|k| if k % 2 == 0 { let a = time(old); [a, time(new)] } else { let b = time(new); [time(old), b] }).collect();
                let mut middle = |f: fn(&[f64; 2]) -> f64| {
                    pairs.sort_by(|a, b| f(a).total_cmp(&f(b)));
                    f(&pairs[7])
                };
                let (a, b, ratio) = (middle(|p| p[0]), middle(|p| p[1]), middle(|p| p[1] / p[0]));
                println!("{n}^3, {rings} rings, {name}: {a:.2} ms before, {b:.2} ms now, ratio {ratio:.3}");
            }
        }
    }
}
