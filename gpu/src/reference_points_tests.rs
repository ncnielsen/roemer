//! The kernels at the reference points of the core crate (`solver/tests/reference_points`, made by `tools/reference-points`): answers
//! computed with 50 digits by programs that share nothing with the solver. The other tests of this crate say that card and processor
//! agree, this one that both are right. With `--features emulate` it needs no card. The bounds are those of the core crate's
//! `reference_points_tests.rs`, and their reason stands there.

#[path = "../../solver/tests/reference_points/reader.rs"]
mod reader;

use crate::device::{CudaSlice, PushKernelArg};
use crate::{blocks, Gpu, GpuZ4c, Storage};
use roemer_core::spacetime::gh::equations::GhParams;
use roemer_core::spacetime::gh::grid::{GhBoundary, GhGrid};
use roemer_core::spacetime::sgb::equations::MghParams;
use roemer_core::spacetime::sgb::grid::{flat, ScalarScheme, SgbKernel};
use roemer_core::spacetime::z4c::*;
use reader::{fluid as shared, grid, middle, operators as shared_operators, read, Comparison, Point, GRID, GRID_GH, SPACING};

/// Whether to run: a card, or the emulation.
fn ready() -> bool {
    let there = crate::gpu_available();
    if !there {
        println!("reference points on the card skipped: no GPU device");
    }
    there
}

/// All four systems of the Z4 family with every gauge and damping of the file, through `z4c_rhs_interior` with the matter handed over
/// as the fluid's is.
#[test]
fn reference_points_of_the_z4c_kernel() {
    if !ready() {
        return;
    }
    const F: usize = Z4C_FIELDS;
    let points = read("z4.txt", 24 + 240);
    let mut c = Comparison::new("Z4 family, kernel", 2e-13);
    let mut card: Option<(GpuZ4c, CudaSlice<f64>)> = None;
    let mut number = String::new();
    for p in &points {
        if p.name == "state" {
            number = p.text("number").into();
            let data = grid(GRID, p.values("u"), p.values("d1"), p.values("d2"));
            let matter: Vec<f64> = p.values("matter").iter().flat_map(|&v| vec![v; GRID.pow(3)]).collect();
            match card.as_mut() {
                Some((g, _)) => g.upload_state(&data).unwrap(),
                None => card = GpuZ4c::of_star(GRID, SPACING, &data, Storage::Rk4).map(|g| g.gpu.stream.clone_htod(&matter).map(|s| (g, s)).unwrap()).ok(),
            }
            let (g, s) = card.as_mut().unwrap();
            g.gpu.stream.memcpy_htod(&matter, s).unwrap();
            continue;
        }
        let coefficient = if p.number("coefficient") == 1.0 { DriverCoefficient::One } else { DriverCoefficient::ThreeQuarters };
        let shift = match p.text("shift") {
            "gamma-driver" => Shift::GammaDriver { eta: p.number("eta"), coefficient },
            "harmonic" => Shift::Harmonic,
            _ => Shift::Frozen,
        };
        let prm = Z4cParams::default()
            .with_formulation(Formulation::parse(p.text("formulation")).unwrap())
            .with_damping(p.number("kappa1"), p.number("kappa2"))
            .with_damping_divided_by_lapse(p.text("by_lapse") == "1")
            .with_lapse(Lapse::parse(p.text("lapse")).unwrap())
            .with_shift(shift)
            .with_ricci_gamma(RicciGamma::parse(&p.text("ricci").replace('-', "_")).unwrap());
        let (g, stress) = card.as_mut().unwrap();
        g.rhs_interior_of_star(&prm, 0.1, stress).unwrap();
        let r = g.download_rhs().unwrap();
        let r = &r[middle(GRID) * F..middle(GRID) * F + F];
        let want = p.values("rates");
        for (name, k) in [("chi", 0..1), ("metric", 1..7), ("Khat", 7..8), ("A", 8..14), ("Theta", 14..15), ("Gamma", 15..18), ("lapse", 18..19), ("shift", 19..22)] {
            c.group(&format!("{}/{} {name}", p.text("formulation"), p.text("ricci")), &format!("state {number} {:?}", p.options), &r[k.clone()], &want[k], 1.0);
        }
    }
    c.finish(240 * 8);
}

#[test]
fn reference_points_of_the_harmonic_kernel() {
    if !ready() {
        return;
    }
    const NF: usize = 24;
    let mut c = Comparison::new("generalized harmonic, kernel", 2e-13);
    for (n, s) in read("harmonic.txt", 48).iter().enumerate() {
        let x = |k: &str| s.number(k);
        let p = GhParams { gamma0: x("gamma0"), mu_l: x("mu_l"), mu_s: x("mu_s"), exponent: x("exponent"), velocity: [x("vx"), x("vy"), x("vz")] };
        let mut g = GhGrid::new(GRID_GH, SPACING, GhBoundary::Fixed, [0.0; 3]);
        g.raw_mut().copy_from_slice(&grid(GRID_GH, s.values("u"), s.values("d1"), s.values("d2")));
        for shift_term in [false, true] {
            g.set_shift_term(shift_term);
            let r = crate::gh::GpuGhGrid::new(&g, &p, 0.1).unwrap().rhs().unwrap();
            for (name, k) in [("metric", 0..10), ("Q", 10..20), ("source rate", 20..24)] {
                c.group(name, &format!("point {n} {:?}", s.options), &r[middle(GRID_GH) * NF..][k.clone()], &s.values("rates")[k], 1.0);
            }
        }
    }
    c.finish(48 * 6);
}

#[test]
fn reference_points_of_the_gauss_bonnet_kernel() {
    if !ready() {
        return;
    }
    const NF: usize = 27;
    let mut c = Comparison::new("scalar Gauss-Bonnet, kernel", 2e-13);
    for (n, s) in read("gauss_bonnet.txt", 40).iter().enumerate().filter(|(_, s)| s.number("b2") == 0.0) {
        let x = |k: &str| s.number(k);
        let params = MghParams { a_tilde: x("a_tilde"), a_hat: x("a_hat"), kappa: x("kappa"), rho: x("rho") };
        let kernel = SgbKernel { lambda: x("lambda"), params, velocity: [x("vx"), x("vy"), x("vz")], scalar: ScalarScheme::Centred };
        let mut g = GhGrid::new(GRID_GH, SPACING, GhBoundary::Fixed, [0.0; 3]).with_fields(flat());
        g.raw_mut().copy_from_slice(&grid(GRID_GH, s.values("u"), s.values("d1"), s.values("d2")));
        let r = crate::sgb::grid(&g, &kernel, 0.1).unwrap().rhs().unwrap();
        for (name, k) in [("metric", 0..11), ("d_t^2", 11..22), ("source rate", 22..27)] {
            c.group(name, &format!("point {n} {:?}", s.options), &r[middle(GRID_GH) * NF..][k.clone()], &s.values("rates")[k], 1.0);
        }
    }
    c.finish(32 * 3);
}

/// The device functions of the fluid, without and with the field, one point per thread: 53 metric values, ρ, v^i, p, Γ, B^i in; the conserved
/// variables, three times flux and speeds, the sources and (with the field) the stress-energy out.
const POINT_KERNEL: &str = r#"
extern "C" __global__ void reference_point(const double* in, double* out, int npts, int field) {
    int p = blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= npts) return;
    const double* m = in + p * 64;
    double q[7];
    for (int k = 0; k < 5; k++) q[k] = m[53 + k];
    q[5] = 0.0; q[6] = 0.0;
    double gamma = m[58];
    const double* b = m + 59;
    double* o = out + p * 42;
    if (field) {
        mh_to_cons(gamma, m, q, b, o);
        for (int a = 0; a < 3; a++) mh_flux(gamma, m, q, b, a, o + 5 + 7 * a, o + 10 + 7 * a, o + 11 + 7 * a);
        mh_source(gamma, m, q, b, o, o + 26);
        mh_stress_energy(gamma, m, q, b, o + 31);
    } else {
        fl_to_cons(gamma, m, q, o);
        for (int a = 0; a < 3; a++) fl_flux(gamma, m, q, a, o + 5 + 7 * a, o + 10 + 7 * a, o + 11 + 7 * a);
        fl_source(gamma, m, q, o, o + 26);
    }
}
"#;

/// The kernels' 53 metric values of a point (fluid.cu: MG … MDG).
fn metric(s: &Point) -> Vec<f64> {
    let m = s.values("metric");
    let g: [f64; 6] = s.array("metric", 0);
    let mut o = [&g[..], &inverse(&g), &[det(&g).sqrt()], &m[6..]].concat();
    assert_eq!(o.len(), 53);
    o.shrink_to_fit();
    o
}

macro_rules! launch {
    ($gpu:expr, $k:expr, $name:literal, $n:expr, $($a:expr),+) => {{
        let f = $k.get($name).unwrap();
        let mut b = $gpu.stream.launch_builder(&f);
        $(b.arg($a);)+
        unsafe { b.launch(blocks($n)) }.unwrap();
    }};
}

/// The kernels of a step of the magnetised fluid on a block of (2 ghost + 2)³ cells with one metric everywhere: the rates of the conserved
/// variables and of A_i, Φ̃. `numbers`: Γ, the spacing, ξ.
#[allow(clippy::too_many_arguments)]
fn block_rates(gpu: &Gpu, k: &crate::NamedKernels, mag: &[f64], u: &[f64], q: &[f64], met: &[f64], numbers: [f64; 3], rec: i32, ghost: usize) -> (Vec<f64>, Vec<f64>) {
    let [gamma, h, xi] = numbers;
    let d = 2 * ghost + 2;
    let (cells, nv) = (d * d * d, (d + 1).pow(3));
    let (nc, g) = (d as i32, ghost as i32);
    let up = |v: &[f64]| gpu.stream.clone_htod(v).unwrap();
    let (mag, u, q, mets) = (up(mag), up(u), up(q), up(&met.repeat(cells)));
    // the vertices: γ_ij, √γ, lapse, shift
    let vm = up(&[&met[..6], &met[12..13], &met[19..23]].concat().repeat(nv));
    let zeros = |n: usize| gpu.stream.alloc_zeros::<f64>(n).unwrap();
    let (mut bt, mut bc, mut faces, mut fd) = (zeros(3 * nv), zeros(3 * cells), zeros(15 * cells), zeros(3 * cells * crate::fluid_tree::FDSZ));
    let (mut ku, mut gauge, mut km) = (zeros(5 * cells), zeros(nv), zeros(4 * nv));
    let (none, mut none2, mut none3) = (zeros(1), zeros(1), zeros(1));
    launch!(gpu, k, "mh_face_fields", nv, &mag, &mut bt, &nc, &h);
    launch!(gpu, k, "mh_cell_fields", cells, &bt, &mets, &mut bc, &nc);
    launch!(gpu, k, "mh_faces", 3 * cells, &u, &q, &mets, &bc, &bt, &mut faces, &mut fd, &nc, &gamma, &g, &rec, &0i32, &0.1f64, &none, &none, &mut none2, &0i32);
    launch!(gpu, k, "mh_rhs", cells, &u, &q, &mets, &bc, &faces, &mut ku, &nc, &h, &gamma, &g, &none, &none, &none2, &mut none3, &0i32);
    launch!(gpu, k, "mh_gauge", nv, &mag, &vm, &mut gauge, &nc, &g);
    launch!(gpu, k, "mh_emf", 3 * nv, &fd, &bt, &vm, &gauge, &mut km, &nc, &h, &g, &rec);
    launch!(gpu, k, "mh_phi", nv, &mag, &vm, &mut km, &nc, &h, &g, &xi);
    (gpu.stream.clone_dtoh(&ku).unwrap(), gpu.stream.clone_dtoh(&km).unwrap())
}

#[test]
fn reference_points_of_the_fluid_kernels() {
    if !ready() {
        return;
    }
    let gpu = Gpu::new().unwrap();
    let source = crate::fluid_tree::tree_source(true, Default::default()) + POINT_KERNEL;
    let names = ["reference_point", "fluid_stress", "mh_face_fields", "mh_cell_fields", "mh_faces", "mh_rhs", "mh_gauge", "mh_emf", "mh_phi"];
    let k = gpu.load_named(&source, &names).unwrap();
    let up = |v: &[f64]| gpu.stream.clone_htod(v).unwrap();
    let mut speeds = Comparison::new("fluid, speeds, kernel", 1e-13);
    for (file, field) in [("fluid.txt", 0i32), ("magnetised.txt", 1)] {
        let mut c = Comparison::new(if field == 1 { "magnetised fluid, kernels" } else { "fluid, kernels" }, 5e-13);
        let mut rates = Comparison::new("vector potential, kernels", 1e-13);
        let points = read(file, 60);
        let input: Vec<f64> = points
            .iter()
            .flat_map(|s| {
                let b = if field == 1 { s.array("field", 0) } else { [0.0; 3] };
                [&metric(s)[..], s.values("primitives"), &[s.number("gamma")], &b, &[0.0; 2]].concat()
            })
            .collect();
        let n = points.len() as i32;
        let mut out = gpu.stream.alloc_zeros::<f64>(points.len() * 42).unwrap();
        let input = up(&input);
        launch!(gpu, k, "reference_point", points.len(), &input, &mut out, &n, &field);
        let out = gpu.stream.clone_dtoh(&out).unwrap();
        for (i, s) in points.iter().enumerate() {
            let place = format!("point {i}");
            let o = &out[i * 42..(i + 1) * 42];
            let gi = inverse(&s.array("metric", 0));
            let flux = |a: usize| (o[5 + 7 * a..10 + 7 * a].try_into().unwrap(), o[10 + 7 * a], o[11 + 7 * a]);
            shared::check_point(&mut c, (field == 0).then_some(&mut speeds), s, &gi, &place, &o[..5], flux, &o[26..31]);
            if field == 1 {
                shared::check_stress(&mut c, "", s, &place, &o[31..]);
            }
            // the kernels that run over a grid, with the same fluid and metric everywhere
            let (gamma, q, met) = (s.number("gamma"), s.values("primitives"), metric(s));
            if field == 0 {
                let mut z = gpu.stream.alloc_zeros::<f64>(11).unwrap();
                let (q, met) = (up(q), up(&met));
                launch!(gpu, k, "fluid_stress", 1, &q, &met, &mut z, &1i32, &gamma);
                shared::check_stress(&mut c, "", s, &place, &gpu.stream.clone_dtoh(&z).unwrap());
                continue;
            }
            for (rec, ghost) in [(0i32, 2usize), (1, 4)] {
                let (d, h) = (2 * ghost + 2, 0.25);
                let cells = d * d * d;
                let (mag, middle) = shared::potential_on_a_block(s.values("potential"), d, h);
                let (ku, km) = block_rates(&gpu, &k, &mag, &o[..5].repeat(cells), &q.repeat(cells), &met, [gamma, h, s.values("potential")[16]], rec, ghost);
                shared::check_potential_rates(&mut rates, s, &place, &km, middle);
                let cell = ((d / 2) * d + d / 2) * d + d / 2;
                rates.group("sources in the block", &place, &ku[cell * 5..cell * 5 + 5], s.values("sources"), 10.0 * shared::Sizes::of(s, &gi).source);
            }
        }
        c.finish(60 * 33);
        if field == 1 {
            // where four states meet: the weights and speeds of the upwind formula, which cancel in a uniform state
            for (i, s) in read("edges.txt", 30).iter().enumerate() {
                let (d, h, gamma, met) = (6, 0.25, s.number("gamma"), metric(s));
                let states: Vec<f64> = (0..4).flat_map(|q| [&met[..], &s.values("states")[5 * q..5 * q + 5], &[gamma], &s.values("fields")[3 * q..3 * q + 3], &[0.0; 2]].concat()).collect();
                let mut out = gpu.stream.alloc_zeros::<f64>(4 * 42).unwrap();
                let states = up(&states);
                launch!(gpu, k, "reference_point", 4, &states, &mut out, &4i32, &1i32);
                let out = gpu.stream.clone_dtoh(&out).unwrap();
                let (mag, quadrants) = shared::edge_on_a_block(s, d, h);
                let q: Vec<f64> = quadrants.iter().flat_map(|q| s.values("states")[5 * q..5 * q + 5].to_vec()).collect();
                let u: Vec<f64> = quadrants.iter().flat_map(|q| out[42 * q..42 * q + 5].to_vec()).collect();
                let (_, km) = block_rates(&gpu, &k, &mag, &u, &q, &met, [gamma, h, 0.0], 0, 2);
                shared::check_edge(&mut rates, s, &format!("edge {i}"), &km, ((d / 2) * (d + 1) + d / 2) * (d + 1) + d / 2);
            }
            rates.finish(60 * 10 + 30);
        }
    }
    speeds.finish(180);
}

/// An n³ periodic box inside three layers of copies: the kernels know open boxes only.
fn padded(data: &[f64], n: usize, nf: usize) -> Vec<f64> {
    let m = n + 6;
    let of = |i: usize| (i + n - 3) % n;
    (0..m * m * m).flat_map(|p| (0..nf).map(move |f| (p, f))).map(|(p, f)| data[((of(p / (m * m)) * n + of((p / m) % m)) * n + of(p % m)) * nf + f]).collect()
}

/// The box of [`padded`] without its layers.
fn cut(data: &[f64], n: usize, nf: usize) -> Vec<f64> {
    let m = n + 6;
    (0..n * n * n).flat_map(|p| (0..nf).map(move |f| (p, f))).map(|(p, f)| data[(((p / (n * n) + 3) * m + (p / n) % n + 3) * m + p % n + 3) * nf + f]).collect()
}

/// Differences, advection, dissipation and the outer band of the Z4 family's kernels, on noise.
#[test]
fn reference_points_of_the_z4_grid_kernels() {
    if !ready() {
        return;
    }
    for f in [Formulation::Z4c, Formulation::Ccz4, Formulation::Z4cc, Formulation::Bssn] {
        shared_operators::check_z4(&format!("grid, {}, kernel", f.name()), 1e-12, Z4C_FIELDS, |d, c| {
            let p = Z4cParams::default()
                .with_formulation(f)
                .with_shift(Shift::GammaDriver { eta: 0.0, coefficient: DriverCoefficient::ThreeQuarters })
                .with_ko_shift_weight(c.by_shift)
                .with_dissipation_weight(if c.root { DissipationWeight::SqrtChi } else { DissipationWeight::One });
            let (n, data) = if c.edge.is_some() { (c.n, d.to_vec()) } else { (c.n + 6, padded(d, c.n, Z4C_FIELDS)) };
            let mut g = GpuZ4c::new(n, SPACING, Z4C_FIELDS, &data).unwrap();
            g.set_radpower(c.edge.flatten()).unwrap();
            g.rhs(&p, c.sigma).unwrap();
            let r = g.download_rhs().unwrap();
            if c.edge.is_some() { r } else { cut(&r, c.n, Z4C_FIELDS) }
        });
    }
}

/// The same of the generalized harmonic kernel: dissipation, the shift's term and the outer band.
#[test]
fn reference_points_of_the_harmonic_grid_kernels() {
    if !ready() {
        return;
    }
    const NF: usize = 24;
    let mut c = Comparison::new("generalized harmonic grid, kernel", 1e-12);
    let base: [f64; NF] = std::array::from_fn(GhGrid::flat);
    let whole = shared_operators::field(11, &base, |_| true);
    let prm = GhParams { gamma0: 0.3, mu_l: 0.2, mu_s: 0.1, exponent: 0.0, velocity: [0.0; 3] };
    let rates = |boundary: GhBoundary, n: usize, data: &[f64], sigma: f64, term: bool| {
        let mut g = GhGrid::new(n, SPACING, boundary, [0.0; 3]);
        g.raw_mut().copy_from_slice(data);
        g.set_shift_term(term);
        crate::gh::GpuGhGrid::new(&g, &prm, sigma).unwrap().rhs().unwrap()
    };
    let of_box = |sigma, term| cut(&rates(GhBoundary::Fixed, 17, &padded(&whole, 11, NF), sigma, term), 11, NF);
    let (plain, dissipated, shifted) = (of_box(0.0, false), of_box(0.4, false), of_box(0.0, true));
    let (free, fixed) = (rates(GhBoundary::Radiative, 11, &whole, 0.1, false), rates(GhBoundary::Fixed, 11, &whole, 0.1, false));
    for s in read("operators.txt", 100).iter().filter(|s| s.name == "harmonic" || s.name == "harmonic_edge") {
        let (p, i) = shared_operators::place(s, "at", 11);
        let (at, place) = (p * NF..p * NF + NF, format!("{i:?}"));
        if s.name == "harmonic" {
            let less = |r: &[f64], by: f64| at.clone().map(|q| (r[q] - plain[q]) / by).collect::<Vec<f64>>();
            c.group("dissipation", &place, &less(&dissipated, 0.4), s.values("dissipation"), 1.0);
            c.group("term of the shift", &place, &less(&shifted, 1.0), s.values("shift_term"), 1.0);
        } else {
            c.group("outer edge", &place, &free[at.clone()], s.values("condition"), 1.0);
            c.group("given edge", &place, &fixed[at], &[0.0; NF], 1.0);
        }
    }
    c.finish(3 * 2 + 8 * 2);
}
