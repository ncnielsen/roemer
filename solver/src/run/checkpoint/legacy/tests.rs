//! Tests of the old-format readers on hand-built files (NRCKPT02–04, which no current code writes) and on a
//! Simulation v3 file built by the 0.9 writer (kept in the test). The fixtures written by the 0.9 loops (NRCKPT05, NRCKFL01, NRCKFT01,
//! Simulation v3 of the pump) are read in `solver/tests/legacy_fixtures.rs`.
use super::*;

/// Writes the old formats' fields (as the 0.9 `Ck` writer).
struct W(Vec<u8>);
impl W {
    fn u64(&mut self, v: u64) {
        self.0.extend_from_slice(&v.to_le_bytes());
    }
    fn f64s(&mut self, v: &[f64]) {
        self.u64(v.len() as u64);
        for x in v {
            self.0.extend_from_slice(&x.to_le_bytes());
        }
    }
    fn bytes(&mut self, v: &[u8]) {
        self.u64(v.len() as u64);
        self.0.extend_from_slice(v);
    }
}

const VACUUM: &str = "format = 2\n[grid]\nspacing = 0.4\npoints = 9\nlevels = 2\n[initial_data]\nkind = \"punctures\"\n[[initial_data.puncture]]\nmass = 1.0\nposition = [0.05, 0.05, 0.05]\n[evolution]\nt_end = 0.8\n[[observe]]\nkind = \"track\"\nevery = 0.1\n[[observe]]\nkind = \"horizon\"\nevery = 0.2\npuncture = 1\nr0 = 0.5\n";

/// An NRCKPT02/03/04/05 file of `VACUUM` (one box per level for 02/03), with recognisable values.
fn vacuum_file(magic: &[u8; 8]) -> (Vec<u8>, Vec<u8>) {
    let v4 = magic == b"NRCKPT04" || magic == b"NRCKPT05";
    let output = crate::run::output::RunOutput::new().to_bytes().unwrap();
    let mut w = W(magic.to_vec());
    w.bytes(b"the identity");
    w.u64(4);
    w.f64s(&[0.4]);
    if v4 {
        w.u64(2);
        for (l, o) in [[0.0; 3], [0.1, 0.0, 0.0]].iter().enumerate() {
            w.u64(1);
            w.u64(9);
            w.f64s(o);
            w.u64(l as u64 * 0);
        }
        w.u64(0);
        w.u64(1);
        w.f64s(&[7.0, 8.0]);
    } else {
        w.f64s(&[0.0, 0.0, 0.0, 0.1, 0.0, 0.0]);
        w.u64(0);
        w.u64(1);
        w.f64s(&[7.0, 8.0]);
    }
    w.f64s(&[1.0, 2.0]);
    w.f64s(&[3.0]);
    w.f64s(&[0.05, 0.05, 0.05]);
    w.f64s(&[0.5, 0.6]);
    w.f64s(&[0.1, 0.2]);
    // flux states: none, one
    w.u64(0);
    w.u64(1);
    w.f64s(&[9.0, 9.5]);
    w.f64s(&[0.25]);
    if magic != b"NRCKPT02" {
        w.u64(0);
        w.u64(1);
        w.f64s(&[1.5, 2.5, 3.5, 4.5]);
    }
    if magic == b"NRCKPT05" {
        w.u64(2);
        w.u64(1);
        w.f64s(&[1.75]);
    }
    w.bytes(&output);
    (w.0, output)
}

#[test]
fn reads_every_vacuum_format() {
    let rf = crate::run::runfile::parse(VACUUM).unwrap();
    for (magic, format) in [(b"NRCKPT02", Format::Nrckpt02), (b"NRCKPT03", Format::Nrckpt03), (b"NRCKPT04", Format::Nrckpt04), (b"NRCKPT05", Format::Nrckpt05)] {
        let (bytes, output) = vacuum_file(magic);
        assert_eq!(detect(&bytes), Some(format));
        let l = read(&bytes, Some(&rf)).unwrap();
        assert_eq!((l.format, l.identity_v1.as_str()), (format, "the identity"));
        let ck = &l.checkpoint;
        assert_eq!(ck.header["system"].as_str(), Some("vacuum_tree"));
        assert_eq!(ck.header["legacy"]["format"].as_str(), Some(format.name()));
        assert_eq!(ck.header["identity"]["version"].as_integer(), Some(1));
        let clock = ck.header["clock"].as_table().unwrap();
        assert_eq!((clock["step"].as_integer(), clock["steps"].as_integer()), (Some(4), Some(8)));
        assert_eq!(clock["t"].as_str(), Some(format!("{:016x}", 0.4f64.to_bits()).as_str()));
        let lay = layout(ck.section("tree.layout").unwrap()).unwrap();
        assert_eq!(lay, [vec![(9, [0.0; 3], 0)], vec![(9, [0.1, 0.0, 0.0], 0)]], "{format:?}");
        assert_eq!(ck.section("tree.fields").unwrap().as_f64().unwrap(), [1.0, 2.0, 3.0]);
        assert_eq!(ck.section("tree.older").unwrap().as_f64().unwrap(), [7.0, 8.0]);
        assert_eq!(ck.section("tree.older.present").unwrap().as_bytes().unwrap(), [0, 1]);
        assert_eq!(ck.section("controller/tracking").unwrap().as_f64().unwrap(), [0.05, 0.05, 0.05]);
        let found: &[f64] = if magic == b"NRCKPT05" { &[2.0, 0.0] } else { &[0.0, 0.0] };
        assert_eq!(ck.section("observer/0/track").unwrap().as_f64().unwrap(), [&[0.1, 0.5, 0.0, 0.0][..], found].concat());
        let h = ck.section("observer/1/horizon").unwrap().as_f64().unwrap();
        let coefs: &[f64] = if magic == b"NRCKPT02" { &[0.0] } else { &[1.0, 4.0, 1.5, 2.5, 3.5, 4.5] };
        let search: &[f64] = if magic == b"NRCKPT05" { &[1.0, 1.75] } else { &[0.0, 0.0] };
        assert_eq!(h, [&[0.2, 0.6, 1.0, 2.0, 9.0, 9.5, 0.25][..], coefs, search].concat(), "{format:?}");
        assert_eq!(ck.section("output").unwrap().as_bytes().unwrap(), output);
        // the converted checkpoint is a valid container
        let back = Checkpoint::from_bytes(&ck.to_bytes().unwrap(), &|_| true).unwrap();
        assert_eq!(&back, ck);
        // damaged files: truncated, trailing bytes, without the run file, another run file's observers
        assert!(matches!(read(&bytes[..bytes.len() - 3], Some(&rf)), Err(Error::Corrupt(_))));
        assert!(matches!(read(&[bytes.clone(), vec![0]].concat(), Some(&rf)), Err(Error::Corrupt(_))));
        assert!(matches!(read(&bytes, None), Err(Error::Refused(_))));
        let other = crate::run::runfile::parse(&VACUUM.replace("[[observe]]\nkind = \"track\"\nevery = 0.1\n", "")).unwrap();
        assert!(read(&bytes, Some(&other)).is_err());
    }
    assert_eq!(detect(b"ROEMERCK...."), None);
    assert!(matches!(read(b"NRCKPT01xxxxxxxx", None), Err(Error::Refused(_))));
}

/// A Simulation v3 checkpoint as the 0.9 `Simulation` wrote it (its writer, kept here since 0.10 writes the
/// container): an f64 header (magic, steps, next step, the configuration's length, the meta numbers' count, the
/// observers' count and lengths, the data's length), the configuration, the meta numbers, the observers' states and
/// the grid.
pub(crate) fn simulation_v3_bytes(steps: usize, next_step: usize, config: &str, meta: &[f64], observers: &[Vec<f64>], data: &[f64]) -> Vec<u8> {
    let mut head = vec![SIMULATION_V3_MAGIC, steps as f64, next_step as f64, config.len() as f64, meta.len() as f64, observers.len() as f64];
    head.extend(observers.iter().map(|o| o.len() as f64));
    head.push(data.len() as f64);
    let mut b: Vec<u8> = head.iter().flat_map(|x| x.to_le_bytes()).collect();
    b.extend_from_slice(config.as_bytes());
    for x in meta.iter().chain(observers.iter().flatten()).chain(data) {
        b.extend_from_slice(&x.to_le_bytes());
    }
    b
}

#[test]
fn reads_a_simulation_v3_checkpoint() {
    let raw = 9 * 9 * 9 * 22;
    let data: Vec<f64> = (0..raw).map(|i| i as f64 * 0.5).collect();
    let bytes = simulation_v3_bytes(8, 3, "the configuration", &[2.5, 7.0], &[], &data);
    assert_eq!(detect(&bytes), Some(Format::SimulationV3));
    let l = read(&bytes, None).unwrap();
    assert_eq!(l.identity_v1, "the configuration");
    let ck = &l.checkpoint;
    assert_eq!(ck.header["system"].as_str(), Some("single_grid"));
    assert_eq!((ck.header["clock"]["step"].as_integer(), ck.header["clock"]["steps"].as_integer()), (Some(3), Some(8)));
    assert_eq!(ck.section("simulation.meta").unwrap().as_f64().unwrap(), [2.5, 7.0]);
    assert_eq!(ck.section("grid.data").unwrap().as_f64().unwrap(), &data[..]);
    assert!(ck.sections.iter().all(|s| !s.name.starts_with("observer/")), "no observers added");
    assert!(matches!(read(&bytes[..bytes.len() - 8], None), Err(Error::Corrupt(_))));
    let with_obs = simulation_v3_bytes(8, 3, "c", &[], &[vec![1.0, 2.0], vec![]], &data);
    let ck = read(&with_obs, None).unwrap().checkpoint;
    assert_eq!(ck.section("observer/0/simulation").unwrap().as_f64().unwrap(), [1.0, 2.0]);
    assert_eq!(ck.section("observer/1/simulation").unwrap().as_f64().unwrap().len(), 0);
}
