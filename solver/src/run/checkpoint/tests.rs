//! Tests of the checkpoint container: round trip, layout, atomic write with `.prev`, fallback on damaged files,
//! unknown sections, finiteness.
use super::*;

fn temp(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("nr-ckpt-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn header(step: i64) -> toml::Table {
    let text = format!(
        "checkpoint_format = 1\nsystem = \"fluid_tree\"\n[writer]\nversion = \"0.10.0\"\n[identity]\nversion = 2\nstate = \"\"\"\n[grid]\nspacing = 0.5\n\"\"\"\nobservers = [\"horizon\"]\n[clock]\nstep = {step}\nt = \"{:016x}\"\n",
        (0.25 * step as f64).to_bits()
    );
    text.parse().unwrap()
}

fn sample(step: i64) -> Checkpoint {
    Checkpoint {
        header: header(step),
        sections: vec![
            Section::bytes("tree.layout", 1, b"levels = 3".to_vec()),
            Section::f64("tree.fields", 2, (0..1000).map(|i| (i as f64).sin() * step as f64).collect()),
            Section::f64("observer/0/horizon", 1, vec![f64::NAN, 1.5, -0.0]),
            Section::f64("empty", 1, vec![]),
            Section::bytes("output", 1, vec![]),
            Section::bytes("ext:notes", 3, b"skip me".to_vec()).optional(),
        ],
    }
}

/// The names this "program" understands (not `ext:notes`).
fn known(name: &str) -> bool {
    matches!(name, "tree.layout" | "tree.fields" | "empty" | "output") || name.starts_with(OBSERVER_PREFIX)
}

fn all(_: &str) -> bool {
    true
}

/// Compare two checkpoints, NaN equal to NaN (computationally equivalent, identical to the last bit).
fn same(a: &Checkpoint, b: &Checkpoint) -> bool {
    a.header == b.header
        && a.sections.len() == b.sections.len()
        && a.sections.iter().zip(&b.sections).all(|(x, y)| {
            x.name == y.name
                && x.version == y.version
                && x.optional == y.optional
                && match (&x.payload, &y.payload) {
                    (Payload::F64(u), Payload::F64(v)) => u.len() == v.len() && u.iter().zip(v).all(|(p, q)| p.to_bits() == q.to_bits()),
                    (p, q) => p == q,
                }
        })
}

#[test]
fn round_trip_keeps_everything_bit_for_bit() {
    let ck = sample(7);
    let bytes = ck.to_bytes().unwrap();
    let back = Checkpoint::from_bytes(&bytes, &all).unwrap();
    assert!(same(&ck, &back), "{back:?}");
    // NaN and −0 in an observer section survive exactly
    let h = back.section("observer/0/horizon").unwrap().as_f64().unwrap();
    assert!(h[0].is_nan() && h[2].to_bits() == (-0.0f64).to_bits());
    assert_eq!(back.section("tree.layout").unwrap().as_bytes(), Some(&b"levels = 3"[..]));
    assert_eq!(back.header["clock"]["step"].as_integer(), Some(7));
    // writing again gives the same bytes
    assert_eq!(back.to_bytes().unwrap(), bytes);
}

/// The layout of design section 3, checked byte by byte on a small file.
#[test]
fn binary_layout_is_as_documented() {
    let mut header = toml::Table::new();
    header.insert("system".into(), toml::Value::String("single_grid".into()));
    let ck = Checkpoint { header, sections: vec![Section::f64("u", 4, vec![1.0, -2.5]), Section::bytes("b", 1, vec![9, 8, 7])] };
    let bytes = ck.to_bytes().unwrap();
    assert_eq!(&bytes[..8], b"ROEMERCK");
    assert_eq!(u32::from_le_bytes(bytes[8..12].try_into().unwrap()), 1);
    let hlen = u64::from_le_bytes(bytes[12..20].try_into().unwrap()) as usize;
    let htext = std::str::from_utf8(&bytes[20..20 + hlen]).unwrap();
    let h: toml::Table = htext.parse().unwrap();
    assert_eq!(h["system"].as_str(), Some("single_grid"));
    assert_eq!(h["sections"]["u"]["version"].as_integer(), Some(4));
    assert_eq!(h["sections"]["u"]["kind"].as_str(), Some("f64"));
    assert_eq!(h["sections"]["b"]["kind"].as_str(), Some("bytes"));
    assert_eq!(h["sections"]["b"]["optional"].as_bool(), Some(false));
    // first section: u16 name_len, name, u32 version, u8 kind, u64 len, payload, u32 crc32 of all that
    let s = 20 + hlen;
    assert_eq!(u16::from_le_bytes(bytes[s..s + 2].try_into().unwrap()), 1);
    assert_eq!(bytes[s + 2], b'u');
    assert_eq!(u32::from_le_bytes(bytes[s + 3..s + 7].try_into().unwrap()), 4);
    assert_eq!(bytes[s + 7], 0);
    assert_eq!(u64::from_le_bytes(bytes[s + 8..s + 16].try_into().unwrap()), 16);
    assert_eq!(f64::from_le_bytes(bytes[s + 16..s + 24].try_into().unwrap()), 1.0);
    assert_eq!(f64::from_le_bytes(bytes[s + 24..s + 32].try_into().unwrap()), -2.5);
    let end1 = s + 32;
    assert_eq!(u32::from_le_bytes(bytes[end1..end1 + 4].try_into().unwrap()), crc32::crc32(&bytes[s..end1]));
    // second section, then "END." and the CRC of everything before it
    let s2 = end1 + 4;
    assert_eq!(bytes[s2 + 7], 1);
    assert_eq!(&bytes[s2 + 16..s2 + 19], &[9, 8, 7]);
    let n = bytes.len();
    assert_eq!(&bytes[n - 8..n - 4], b"END.");
    assert_eq!(n, s2 + 19 + 4 + 8);
    assert_eq!(u32::from_le_bytes(bytes[n - 4..].try_into().unwrap()), crc32::crc32(&bytes[..n - 4]));
}

#[test]
fn unknown_sections_refused_unless_optional() {
    let bytes = sample(1).to_bytes().unwrap();
    // `ext:notes` is optional: skipped, everything else read
    let back = Checkpoint::from_bytes(&bytes, &known).unwrap();
    assert!(back.section("ext:notes").is_none() && back.section("tree.fields").is_some());
    assert_eq!(back.sections.len(), 5);
    // a required section this program does not know: refused (not "damaged", so no fallback to .prev)
    let err = Checkpoint::from_bytes(&bytes, &|n| n != "tree.layout").unwrap_err();
    assert!(matches!(err, Error::Refused(ref m) if m.contains("unknown section `tree.layout`")), "{err}");
}

#[test]
fn every_damaged_byte_and_every_truncation_is_found() {
    let ck = Checkpoint {
        header: header(2),
        sections: vec![Section::f64("tree.fields", 1, vec![0.5, 1.5, 2.5]), Section::bytes("output", 1, b"abc".to_vec())],
    };
    let good = ck.to_bytes().unwrap();
    assert!(Checkpoint::from_bytes(&good, &all).is_ok());
    // flipping any one bit anywhere makes the file unreadable (never silently accepted)
    for i in 0..good.len() {
        for bit in [0u8, 3, 7] {
            let mut bad = good.clone();
            bad[i] ^= 1 << bit;
            assert!(Checkpoint::from_bytes(&bad, &all).is_err(), "bit {bit} of byte {i} flipped, still accepted");
        }
    }
    // every truncation, and extra bytes at the end, are damage
    for n in 0..good.len() {
        let e = Checkpoint::from_bytes(&good[..n], &all).unwrap_err();
        assert!(matches!(e, Error::Corrupt(_)) || n < 8, "cut at {n}: {e}");
    }
    let mut long = good.clone();
    long.push(0);
    assert!(matches!(Checkpoint::from_bytes(&long, &all), Err(Error::Corrupt(_))));
    // payload damage is reported for its section
    let at = good.windows(8).position(|w| w == 1.5f64.to_le_bytes()).unwrap();
    let mut bad = good.clone();
    bad[at] ^= 1;
    let e = Checkpoint::from_bytes(&bad, &all).unwrap_err();
    assert!(e.to_string().contains("tree.fields") && e.to_string().contains("checksum"), "{e}");
}

/// A damaged length field cannot make the reader allocate more than the file holds.
#[test]
fn huge_lengths_are_refused_without_allocating() {
    let good = Checkpoint { header: toml::Table::new(), sections: vec![Section::f64("x", 1, vec![1.0])] }.to_bytes().unwrap();
    let mut bad = good.clone();
    bad[12..20].copy_from_slice(&u64::MAX.to_le_bytes());
    assert!(matches!(Checkpoint::from_bytes(&bad, &all), Err(Error::Corrupt(ref m)) if m.contains("past the end")));
    let hlen = u64::from_le_bytes(good[12..20].try_into().unwrap()) as usize;
    let len_at = 20 + hlen + 2 + 1 + 4 + 1;
    let mut bad = good.clone();
    bad[len_at..len_at + 8].copy_from_slice(&(1u64 << 60).to_le_bytes());
    assert!(matches!(Checkpoint::from_bytes(&bad, &all), Err(Error::Corrupt(_))));
}

#[test]
fn other_files_and_versions_are_refused() {
    assert!(matches!(Checkpoint::from_bytes(b"NRCKPT05 and more bytes", &all), Err(Error::Refused(ref m)) if m.contains("not a Roemer checkpoint")));
    let mut v2 = sample(1).to_bytes().unwrap();
    v2[8..12].copy_from_slice(&2u32.to_le_bytes());
    assert!(matches!(Checkpoint::from_bytes(&v2, &all), Err(Error::Refused(ref m)) if m.contains("container version 2")));
}

#[test]
fn writer_refuses_bad_names_and_its_own_key() {
    let mut ck = sample(1);
    ck.sections.push(Section::bytes("output", 1, vec![]));
    assert!(ck.to_bytes().unwrap_err().to_string().contains("twice"));
    let mut ck = sample(1);
    ck.sections.push(Section::bytes("", 1, vec![]));
    assert!(ck.to_bytes().is_err());
    let mut ck = sample(1);
    ck.header.insert("sections".into(), toml::Value::Integer(1));
    assert!(ck.to_bytes().unwrap_err().to_string().contains("[sections]"));
}

#[test]
fn non_finite_state_is_never_written() {
    let d = temp("finite");
    let path = d.join("run.ckpt");
    save(&sample(1), &path).unwrap();
    let mut bad = sample(2);
    if let Payload::F64(v) = &mut bad.sections[1].payload {
        v[17] = f64::INFINITY;
    }
    assert_eq!(bad.non_finite(), Some(("tree.fields", 17)));
    let e = save(&bad, &path).unwrap_err();
    assert!(matches!(e, Error::Refused(ref m) if m.contains("tree.fields") && m.contains("17")), "{e}");
    // nothing changed on disk: the good file stays current, no .prev, no .tmp
    let (back, src) = load(&path, &all, &mut |_| {}).unwrap().unwrap();
    assert_eq!((src, back.header["clock"]["step"].as_integer()), (Source::Current, Some(1)));
    assert!(!prev_path(&path).exists() && !tmp_path(&path).exists());
    // observer sections may hold NaN (sample() has one): written
    assert!(sample(3).non_finite().is_none());
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn atomic_save_keeps_the_previous_file_and_falls_back_to_it() {
    let d = temp("rotate");
    let path = d.join("checkpoints").join("bns.ckpt");
    let mut lines = Vec::new();
    let step = |r: Option<(Checkpoint, Source)>| r.map(|(c, s)| (c.header["clock"]["step"].as_integer().unwrap(), s));
    assert!(load(&path, &known, &mut |l| lines.push(l.to_string())).unwrap().is_none(), "nothing yet");
    save(&sample(1), &path).unwrap();
    assert!(path.exists() && !prev_path(&path).exists());
    save(&sample(2), &path).unwrap();
    assert!(!tmp_path(&path).exists(), "no .tmp left behind");
    assert_eq!(step(load(&path, &known, &mut |_| {}).unwrap()), Some((2, Source::Current)));
    assert_eq!(step(Some((read(&prev_path(&path), &known).unwrap(), Source::Previous))), Some((1, Source::Previous)));
    save(&sample(3), &path).unwrap();
    assert_eq!(step(Some((read(&prev_path(&path), &known).unwrap(), Source::Previous))), Some((2, Source::Previous)));

    // a damaged current file (one byte flipped in the middle): falls back to .prev with a log line
    let mut bytes = std::fs::read(&path).unwrap();
    let mid = bytes.len() / 2;
    bytes[mid] ^= 0x10;
    std::fs::write(&path, &bytes).unwrap();
    assert_eq!(step(load(&path, &known, &mut |l| lines.push(l.to_string())).unwrap()), Some((2, Source::Previous)));
    assert!(lines.last().unwrap().contains("damaged") && lines.last().unwrap().contains(".prev"), "{lines:?}");

    // a truncated current file: the same
    let good = sample(3).to_bytes().unwrap();
    std::fs::write(&path, &good[..good.len() - 3]).unwrap();
    assert_eq!(step(load(&path, &known, &mut |l| lines.push(l.to_string())).unwrap()), Some((2, Source::Previous)));
    assert!(lines.last().unwrap().contains("truncated") || lines.last().unwrap().contains("past the end"), "{lines:?}");

    // interrupted between the two renames: only .prev exists
    std::fs::remove_file(&path).unwrap();
    assert_eq!(step(load(&path, &known, &mut |l| lines.push(l.to_string())).unwrap()), Some((2, Source::Previous)));
    assert!(lines.last().unwrap().contains("missing"));

    // a leftover .tmp from a crash mid-write is ignored and overwritten by the next save
    std::fs::write(tmp_path(&path), b"half a file").unwrap();
    save(&sample(4), &path).unwrap();
    assert_eq!(step(load(&path, &known, &mut |_| {}).unwrap()), Some((4, Source::Current)));
    assert!(!tmp_path(&path).exists());

    // both damaged: an error, not a silent fresh start
    std::fs::write(&path, b"ROEMERCK").unwrap();
    std::fs::write(prev_path(&path), b"ROEMERCK\x01").unwrap();
    assert!(matches!(load(&path, &known, &mut |_| {}), Err(Error::Corrupt(_))));

    // an intact current file that is refused (unknown required section) does not fall back to an older one
    let mut newer = sample(5);
    newer.sections.push(Section::bytes("m1.rad", 1, vec![1]));
    save(&newer, &path).unwrap();
    save(&newer, &path).unwrap();
    assert!(matches!(load(&path, &known, &mut |_| {}), Err(Error::Refused(ref m)) if m.contains("m1.rad")));

    remove(&path);
    assert!(!path.exists() && !prev_path(&path).exists() && !tmp_path(&path).exists());
    let _ = std::fs::remove_dir_all(&d);
}

/// A large state streams through (several write buffers and read chunks) and comes back exactly.
#[test]
fn large_sections_stream_exactly() {
    let d = temp("large");
    let path = d.join("big.ckpt");
    let n = 3 * 8192 + 17;
    let v: Vec<f64> = (0..n).map(|i| (i as f64) * 1e-3 - 7.0).collect();
    let ck = Checkpoint { header: toml::Table::new(), sections: vec![Section::f64("tree.fields", 1, v.clone())] };
    save(&ck, &path).unwrap();
    let (back, _) = load(&path, &all, &mut |_| {}).unwrap().unwrap();
    assert_eq!(back.section("tree.fields").unwrap().as_f64().unwrap(), &v[..]);
    let _ = std::fs::remove_dir_all(&d);
}
