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
