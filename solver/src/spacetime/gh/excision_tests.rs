use super::*;

/// Spin 0.99M: the spheroid lies between the ring singularity and the horizon everywhere; with spin 0 it is the sphere.
#[test]
fn spheroid_between_ring_and_horizon() {
    let (a, rp) = (0.99f64, 1.0 + (1.0f64 - 0.99 * 0.99).sqrt());
    let (e, hor) = (Excision::spheroid([0.0; 3], 0.8, a), Excision::spheroid([0.0; 3], rp, a));
    assert!(e.contains([a, 0.0, 0.0]) && e.contains([0.0, 0.0, 0.79]) && !e.contains([0.0, 0.0, 0.81]));
    assert!((e.reach() - (0.64 + a * a).sqrt()).abs() < 1e-15 && !e.contains([e.reach() + 1e-9, 0.0, 0.0]));
    let geo = Geometry { dims: [65; 3], h: 0.05, corner: [-1.6; 3] };
    let codes = mask(&geo, &e, 3).unwrap();
    for p in 0..geo.npts() {
        let x = geo.point(p / (65 * 65), (p / 65) % 65, p % 65);
        assert!(codes[p] & ACTIVE != 0 || hor.contains(x), "{x:?} is excised outside the horizon");
    }
    let (s, t) = (Excision::sphere([0.0; 3], 1.0), Excision { centre: [0.0; 3], radius: 1.0, spin: 0.0 });
    assert_eq!(mask(&geo, &s, 3).unwrap(), mask(&geo, &t, 3).unwrap());
    assert!(refills(&geo, &e, &codes).len() > 100);
}

/// Spin 0.99M, excised at r = 0.9M: along [`Excision::upstream`] signals travel one way (2H (l·s)² > 1) from r = 0.86M to the horizon, and along the outward
/// diagonal often not. Without spin there is no such direction.
#[test]
fn the_upstream_direction_is_one_way() {
    let a = 0.99f64;
    let (e, inner, hor) = (Excision::spheroid([0.0; 3], 0.9, a), Excision::spheroid([0.0; 3], 0.86, a), Excision::spheroid([0.0; 3], 1.141, a));
    let (mut seen, mut diagonal_fails) = (0, 0);
    let n = 61i64;
    for j in 0..n * n * n {
        let x: [f64; 3] = [j / (n * n), (j / n) % n, j % n].map(|i| (i - n / 2) as f64 * 0.053);
        if inner.contains(x) || !hor.contains(x) {
            continue;
        }
        let b = x.iter().map(|v| v * v).sum::<f64>() - a * a;
        let r = (0.5 * b + (0.25 * b * b + a * a * x[2] * x[2]).sqrt()).sqrt();
        let two_h = 2.0 * r.powi(3) / (r.powi(4) + a * a * x[2] * x[2]);
        let l = [(r * x[0] + a * x[1]) / (r * r + a * a), (r * x[1] - a * x[0]) / (r * r + a * a), x[2] / r];
        let one_way = |s: [i64; 3]| {
            let c: f64 = (0..3).map(|q| s[q] as f64 * l[q]).sum();
            two_h * c * c > s.iter().map(|v| (v * v) as f64).sum::<f64>()
        };
        // near the poles 2H falls to 2r/(r² + a²), still about 1 between the horizons
        seen += 1;
        let s = e.upstream(x).unwrap();
        assert!((0..3).map(|q| s[q] as f64 * l[q]).sum::<f64>() > 0.88 * (s.iter().map(|v| v * v).sum::<i64>() as f64).sqrt(), "{x:?}: {s:?} against {l:?}");
        if two_h > 1.27 {
            assert!(one_way(s), "{x:?}: {s:?}");
        }
        diagonal_fails += usize::from(!one_way(x.map(|v| v.signum() as i64)));
    }
    assert!(seen > 1000 && diagonal_fails * 3 > seen, "{diagonal_fails} of {seen}");
    assert_eq!(Excision::sphere([0.0; 3], 0.9).upstream([1.0, 0.2, 0.3]), None);
}
