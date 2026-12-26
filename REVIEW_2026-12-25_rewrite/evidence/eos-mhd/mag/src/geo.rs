use crate::{read, write};
use numerical_relativity::hydro::eos::{Eos, GammaLaw};
use numerical_relativity::hydro::fluid3d::{Atmosphere, Metric};
use numerical_relativity::hydro::fluid_scheme::{FluidScheme, Reconstruction, Riemann};
use numerical_relativity::hydro::mhd::block::Block;
use numerical_relativity::hydro::mhd::VMetric;
use numerical_relativity::spacetime::z4c::{det, inverse};

pub fn metric(c: &[f64]) -> Metric {
    // g6 K6 alpha beta3 dalpha3 dbeta9 dg18 = 46
    let g: [f64; 6] = c[0..6].try_into().unwrap();
    Metric {
        g,
        gi: inverse(&g),
        sqrtg: det(&g).sqrt(),
        k: c[6..12].try_into().unwrap(),
        alpha: c[12],
        beta: c[13..16].try_into().unwrap(),
        dalpha: c[16..19].try_into().unwrap(),
        dbeta: std::array::from_fn(|i| std::array::from_fn(|k| c[19 + 3 * i + k])),
        dg: std::array::from_fn(|i| std::array::from_fn(|k| c[28 + 6 * i + k])),
    }
}

/// per case 55 numbers: Gamma, metric (46), rho v3 p, B3 -> U5, 3 x (F5, lm, lp), source 5, stress-energy 11
pub fn geo(fi: &str, fo: &str) {
    let x = read(fi);
    let mut out = Vec::new();
    for c in x.chunks_exact(55) {
        let eos: Eos = GammaLaw { gamma: c[0] }.into();
        let m = metric(&c[1..47]);
        let q: [f64; 5] = c[47..52].try_into().unwrap();
        let b: [f64; 3] = c[52..55].try_into().unwrap();
        let val = Atmosphere::default().valencia(&eos, 1e-12);
        let u = val.to_cons_mhd(&m, &q, &b);
        out.extend_from_slice(&u);
        for a in 0..3 {
            let (f, lm, lp) = val.flux_mhd(&m, &q, &b, a);
            out.extend_from_slice(&f);
            out.push(lm);
            out.push(lp);
        }
        out.extend_from_slice(&val.source_mhd(&m, &q, &b, &u));
        out.extend_from_slice(&val.stress_energy_mhd(&m, &q, &b));
    }
    write(fo, &out);
}

/// The rates of a block: header [Gamma, n (active), h, scheme (0 mc-hlle, 1 wenoz-hlle, 2 mp5-hlle), xi], then the cells (46 metric, 5 prim)
/// in the order of the block, then the vertices (g6, alpha, beta3), then mag (4 nv). Out: g, ku, km.
pub fn rates(fi: &str, fo: &str) {
    let x = read(fi);
    let eos: Eos = GammaLaw { gamma: x[0] }.into();
    let n = x[1] as usize;
    let h = x[2];
    let scheme = FluidScheme { reconstruction: [Reconstruction::Mc, Reconstruction::WenoZ, Reconstruction::Mp5][x[3] as usize], riemann: Riemann::Hlle, positivity: false };
    let xi = x[4];
    let g = scheme.ghost();
    let d = n + 2 * g;
    let (nc, nv) = (d * d * d, (d + 1) * (d + 1) * (d + 1));
    let mut p = 5;
    let (mut cells, mut q) = (Vec::new(), Vec::new());
    for _ in 0..nc {
        cells.push(metric(&x[p..p + 46]));
        q.push(<[f64; 5]>::try_from(&x[p + 46..p + 51]).unwrap());
        p += 51;
    }
    let mut verts = Vec::new();
    for _ in 0..nv {
        let gg: [f64; 6] = x[p..p + 6].try_into().unwrap();
        verts.push(VMetric { g: gg, sqrtg: det(&gg).sqrt(), alpha: x[p + 6], beta: x[p + 7..p + 10].try_into().unwrap() });
        p += 10;
    }
    let mag = x[p..p + 4 * nv].to_vec();
    let b = Block { dims: [d; 3], lo: [g; 3], hi: [d - g; 3], h, cells: &cells, verts: &verts, scheme, xi };
    let bt = b.face_fields(&mag);
    let bc = b.cell_fields(&bt);
    let val = Atmosphere::default().valencia(&eos, 1e-12);
    let u: Vec<_> = (0..nc).map(|i| val.to_cons_mhd(&cells[i], &q[i], &bc[i])).collect();
    let (ku, km, _, _, _) = b.rates(&val, &q, &bc, &bt, &u, &mag, &[], &[], 0.1);
    let mut out = vec![g as f64];
    for k in &ku {
        out.extend_from_slice(k);
    }
    out.extend_from_slice(&km);
    write(fo, &out);
}
