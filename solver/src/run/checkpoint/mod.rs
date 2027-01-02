//! The checkpoint container: one binary format for every
//! system, with a TOML header and named, versioned, checksummed sections. The run loop writes it
//! ([`crate::run::drive::drive`]).
//!
//! ## Layout (all integers little-endian)
//!
//! ```text
//! "ROEMERCK" | u32 container_version = 1 | u64 len + header (UTF-8 TOML) | sections… | "END." | u32 crc32(all)
//! section = u16 name_len, name | u32 version | u8 kind (0 = f64 state array, 1 = bytes) | u64 len | payload | u32 crc32
//! ```
//!
//! - A section's CRC covers its bytes from `name_len` to the end of the payload; the final CRC covers every byte of
//!   the file before it (sections and their CRCs included). `len` counts payload bytes (8 per value for kind 0).
//! - The header's `[sections]` table lists every section, `"name" = { version, kind, optional }`;
//!   the writer fills it in and the reader checks the file against it. The rest of the header (identity, clock,
//!   lineage, inputs) belongs to the caller.
//! - A section the reader does not know is refused unless the header marks it `optional = true`; optional unknown
//!   sections are skipped (their checksums are still verified).
//!
//! ## Files
//!
//! [`save`] writes `<path>.tmp`, syncs it, keeps the current file as `<path>.prev` and renames the new one into
//! place (then syncs the folder). [`load`] falls back to `<path>.prev` when the current file is corrupt (a checksum
//! or a length is wrong, or it is truncated), with a log line. Before writing, every kind-0 section except the
//! observers' (`observer/…`, where NaN rows and warm starts are legitimate) must be finite.

pub mod crc32;
pub mod identity;
pub mod sha256;

use crc32::Crc32;
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};

/// The file's first eight bytes.
pub const MAGIC: &[u8; 8] = b"ROEMERCK";
/// The version of the container (the binary framing, not the header's contents).
pub const CONTAINER_VERSION: u32 = 1;
/// The marker after the last section.
pub const END: &[u8; 4] = b"END.";
/// Section-name prefix of observer states, which are not scanned for finiteness.
pub const OBSERVER_PREFIX: &str = "observer/";
/// The header key the container manages.
const SECTIONS_KEY: &str = "sections";

/// What can go wrong reading or writing a checkpoint.
#[derive(Debug)]
pub enum Error {
    /// The operating system refused (missing file, permissions, full disk).
    Io(std::io::Error),
    /// The file is damaged: a checksum, a length or the framing is wrong, or it ends early. [`load`] then falls back
    /// to the previous file.
    Corrupt(String),
    /// The file is intact but cannot be used: another container version, an unknown section not marked optional,
    /// a section that disagrees with the header, or (when saving) a state that is not finite.
    Refused(String),
}

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Error::Io(e) => write!(f, "checkpoint: {e}"),
            Error::Corrupt(m) => write!(f, "checkpoint damaged: {m}"),
            Error::Refused(m) => write!(f, "checkpoint refused: {m}"),
        }
    }
}

impl std::error::Error for Error {}

impl From<Error> for crate::Error {
    fn from(e: Error) -> Self {
        crate::Error::Checkpoint { message: e.to_string() }
    }
}

impl From<std::io::Error> for Error {
    fn from(e: std::io::Error) -> Self {
        if e.kind() == std::io::ErrorKind::UnexpectedEof { Error::Corrupt("the file ends early (truncated)".into()) } else { Error::Io(e) }
    }
}

/// Result of the checkpoint functions.
pub type Result<T> = std::result::Result<T, Error>;

/// A section's contents.
#[derive(Clone, Debug, PartialEq)]
pub enum Payload {
    /// Kind 0: a state array of f64 (scanned for finiteness before saving, unless an observer's).
    F64(Vec<f64>),
    /// Kind 1: any bytes (layouts, run output, controller state).
    Bytes(Vec<u8>),
}

impl Payload {
    fn kind(&self) -> u8 {
        match self {
            Payload::F64(_) => 0,
            Payload::Bytes(_) => 1,
        }
    }

    fn len_bytes(&self) -> u64 {
        match self {
            Payload::F64(v) => 8 * v.len() as u64,
            Payload::Bytes(b) => b.len() as u64,
        }
    }
}

fn kind_name(kind: u8) -> &'static str {
    match kind {
        0 => "f64",
        1 => "bytes",
        _ => "unknown",
    }
}

/// One named, versioned section.
#[derive(Clone, Debug, PartialEq)]
pub struct Section {
    /// Its name, e.g. `tree.fields`, `observer/0/horizon`, `output`.
    pub name: String,
    /// The version of this section's layout (each section evolves on its own).
    pub version: u32,
    /// Readers that do not know this section may skip it.
    pub optional: bool,
    /// Its contents.
    pub payload: Payload,
}

impl Section {
    /// A required f64 section.
    pub fn f64(name: impl Into<String>, version: u32, values: Vec<f64>) -> Self {
        Self { name: name.into(), version, optional: false, payload: Payload::F64(values) }
    }

    /// A required bytes section.
    pub fn bytes(name: impl Into<String>, version: u32, bytes: Vec<u8>) -> Self {
        Self { name: name.into(), version, optional: false, payload: Payload::Bytes(bytes) }
    }

    /// The same section, marked optional.
    pub fn optional(mut self) -> Self {
        self.optional = true;
        self
    }

    /// The values of an f64 section.
    pub fn as_f64(&self) -> Option<&[f64]> {
        match &self.payload {
            Payload::F64(v) => Some(v),
            Payload::Bytes(_) => None,
        }
    }

    /// The bytes of a bytes section.
    pub fn as_bytes(&self) -> Option<&[u8]> {
        match &self.payload {
            Payload::Bytes(b) => Some(b),
            Payload::F64(_) => None,
        }
    }
}

/// A checkpoint in memory: the header (without `[sections]`, which the container writes) and the sections in order.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Checkpoint {
    /// The header's tables (`checkpoint_format`, `system`, `[writer]`, `[identity]`, `[clock]`, …).
    pub header: toml::Table,
    /// The sections, in file order. Names are unique.
    pub sections: Vec<Section>,
}

impl Checkpoint {
    /// The section called `name`.
    pub fn section(&self, name: &str) -> Option<&Section> {
        self.sections.iter().find(|s| s.name == name)
    }

    /// The first non-finite value of a scanned section (every f64 section except the observers'): its section and
    /// index. A checkpoint with one is never written.
    pub fn non_finite(&self) -> Option<(&str, usize)> {
        self.sections.iter().filter(|s| !s.name.starts_with(OBSERVER_PREFIX)).find_map(|s| match &s.payload {
            Payload::F64(v) => v.iter().position(|x| !x.is_finite()).map(|i| (s.name.as_str(), i)),
            Payload::Bytes(_) => None,
        })
    }

    fn check_names(&self) -> Result<()> {
        for (i, s) in self.sections.iter().enumerate() {
            if s.name.is_empty() || s.name.len() > u16::MAX as usize {
                return Err(Error::Refused(format!("section name of {} bytes", s.name.len())));
            }
            if self.sections[..i].iter().any(|t| t.name == s.name) {
                return Err(Error::Refused(format!("section `{}` twice", s.name)));
            }
        }
        if self.header.contains_key(SECTIONS_KEY) {
            return Err(Error::Refused("the header's [sections] is written by the container; leave it out".into()));
        }
        Ok(())
    }

    /// The header text as written: the caller's tables plus `[sections]`.
    pub fn header_text(&self) -> Result<String> {
        self.check_names()?;
        let mut h = self.header.clone();
        let mut list = toml::Table::new();
        for s in &self.sections {
            let mut e = toml::Table::new();
            e.insert("version".into(), toml::Value::Integer(s.version as i64));
            e.insert("kind".into(), toml::Value::String(kind_name(s.payload.kind()).into()));
            e.insert("optional".into(), toml::Value::Boolean(s.optional));
            list.insert(s.name.clone(), toml::Value::Table(e));
        }
        h.insert(SECTIONS_KEY.into(), toml::Value::Table(list));
        toml::to_string(&h).map_err(|e| Error::Refused(format!("header: {e}")))
    }

    /// Write the container to `w` (no finiteness check: [`save`] does that).
    pub fn write_to(&self, w: &mut impl Write) -> Result<()> {
        let header = self.header_text()?;
        let mut out = CrcWriter { inner: w, crc: Crc32::new() };
        out.write_all(MAGIC)?;
        out.write_all(&CONTAINER_VERSION.to_le_bytes())?;
        out.write_all(&(header.len() as u64).to_le_bytes())?;
        out.write_all(header.as_bytes())?;
        for s in &self.sections {
            let mut sec = Crc32::new();
            let mut put = |out: &mut CrcWriter<_>, b: &[u8]| -> std::io::Result<()> {
                sec.update(b);
                out.write_all(b)
            };
            put(&mut out, &(s.name.len() as u16).to_le_bytes())?;
            put(&mut out, s.name.as_bytes())?;
            put(&mut out, &s.version.to_le_bytes())?;
            put(&mut out, &[s.payload.kind()])?;
            put(&mut out, &s.payload.len_bytes().to_le_bytes())?;
            match &s.payload {
                Payload::Bytes(b) => put(&mut out, b)?,
                Payload::F64(v) => {
                    let mut buf = Vec::with_capacity(8 * 8192);
                    for chunk in v.chunks(8192) {
                        buf.clear();
                        for x in chunk {
                            buf.extend_from_slice(&x.to_le_bytes());
                        }
                        put(&mut out, &buf)?;
                    }
                }
            }
            let c = sec.value();
            out.write_all(&c.to_le_bytes())?;
        }
        out.write_all(END)?;
        let total = out.crc.value();
        out.inner.write_all(&total.to_le_bytes())?;
        Ok(())
    }

    /// The container as bytes.
    pub fn to_bytes(&self) -> Result<Vec<u8>> {
        let mut v = Vec::new();
        self.write_to(&mut v)?;
        Ok(v)
    }

    /// Read a container of `size` bytes from `r`. `known(name)` says which sections the caller understands; an
    /// unknown one is refused unless the header marks it optional, and then skipped.
    pub fn read_from(r: &mut impl Read, size: u64, known: &dyn Fn(&str) -> bool) -> Result<Self> {
        let mut inp = CrcReader { inner: r, crc: Crc32::new(), left: size };
        let corrupt = |m: String| Error::Corrupt(m);
        let mut magic = [0u8; 8];
        inp.read_exact(&mut magic)?;
        if &magic != MAGIC {
            return Err(Error::Corrupt("not a Roemer checkpoint, or damaged at its start (no ROEMERCK there)".into()));
        }
        let version = inp.u32()?;
        if version != CONTAINER_VERSION {
            return Err(Error::Refused(format!("container version {version}; this program reads version {CONTAINER_VERSION}")));
        }
        let hlen = inp.u64()?;
        let header = inp.take(hlen)?;
        let header = String::from_utf8(header).map_err(|_| corrupt("the header is not UTF-8".into()))?;
        let mut header: toml::Table = header.parse().map_err(|e| corrupt(format!("the header is not TOML: {e}")))?;
        let listed = match header.remove(SECTIONS_KEY) {
            Some(toml::Value::Table(t)) => t,
            _ => return Err(corrupt("the header has no [sections] table".into())),
        };
        // as many sections as the header lists; the file decides the order, the list is looked up by name
        let mut sections = Vec::new();
        for _ in 0..listed.len() {
            let mut sec = Crc32::new();
            let mut field = |inp: &mut CrcReader<_>, n: u64| -> Result<Vec<u8>> {
                let b = inp.take(n)?;
                sec.update(&b);
                Ok(b)
            };
            let nlen = u16::from_le_bytes(field(&mut inp, 2)?.try_into().unwrap());
            let name = String::from_utf8(field(&mut inp, nlen as u64)?).map_err(|_| corrupt("a section name is not UTF-8".into()))?;
            let version = u32::from_le_bytes(field(&mut inp, 4)?.try_into().unwrap());
            let kind = field(&mut inp, 1)?[0];
            let len = u64::from_le_bytes(field(&mut inp, 8)?.try_into().unwrap());
            let entry = listed
                .get(&name)
                .and_then(|v| v.as_table())
                .ok_or_else(|| corrupt(format!("section `{name}` is not in the header's [sections]")))?;
            let optional = entry.get("optional").and_then(|v| v.as_bool()).unwrap_or(false);
            if entry.get("version").and_then(|v| v.as_integer()) != Some(version as i64) || entry.get("kind").and_then(|v| v.as_str()) != Some(kind_name(kind)) {
                return Err(corrupt(format!("section `{name}` (version {version}, kind {kind}) disagrees with the header")));
            }
            if sections.iter().any(|s: &Section| s.name == name) {
                return Err(corrupt(format!("section `{name}` twice")));
            }
            let keep = known(&name);
            if !keep && !optional {
                return Err(Error::Refused(format!("unknown section `{name}` (version {version}), not marked optional: written by a newer program or an extension this program lacks")));
            }
            let payload = match kind {
                0 => {
                    if len % 8 != 0 {
                        return Err(corrupt(format!("section `{name}`: {len} bytes is not a whole number of f64")));
                    }
                    inp.check_left(len)?;
                    let mut v = Vec::with_capacity((len / 8) as usize);
                    let mut left = len;
                    while left > 0 {
                        let n = left.min(8 * 8192);
                        let b = field(&mut inp, n)?;
                        v.extend(b.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())));
                        left -= n;
                    }
                    Payload::F64(v)
                }
                1 => Payload::Bytes(field(&mut inp, len)?),
                k => return Err(corrupt(format!("section `{name}`: unknown kind {k}"))),
            };
            let stored = inp.u32()?;
            if stored != sec.value() {
                return Err(corrupt(format!("section `{name}`: checksum mismatch")));
            }
            if keep {
                sections.push(Section { name, version, optional, payload });
            }
        }
        let mut end = [0u8; 4];
        inp.read_exact(&mut end)?;
        if &end != END {
            return Err(corrupt("no END. after the last section".into()));
        }
        let computed = inp.crc.value();
        let mut c = [0u8; 4];
        inp.read_exact(&mut c)?;
        if u32::from_le_bytes(c) != computed {
            return Err(corrupt("file checksum mismatch".into()));
        }
        if inp.left != 0 {
            return Err(corrupt(format!("{} bytes after the end", inp.left)));
        }
        Ok(Self { header, sections })
    }

    /// Read a container from bytes (see [`read_from`](Self::read_from)).
    pub fn from_bytes(bytes: &[u8], known: &dyn Fn(&str) -> bool) -> Result<Self> {
        Self::read_from(&mut &bytes[..], bytes.len() as u64, known)
    }
}

/// A writer that keeps the CRC of everything written.
struct CrcWriter<'a, W: Write> {
    inner: &'a mut W,
    crc: Crc32,
}

impl<W: Write> CrcWriter<'_, W> {
    fn write_all(&mut self, b: &[u8]) -> std::io::Result<()> {
        self.crc.update(b);
        self.inner.write_all(b)
    }
}

/// A reader that keeps the CRC of everything read and refuses to read past the file's size (so a damaged length
/// cannot make it allocate more than the file holds).
struct CrcReader<'a, R: Read> {
    inner: &'a mut R,
    crc: Crc32,
    left: u64,
}

impl<R: Read> CrcReader<'_, R> {
    fn check_left(&self, n: u64) -> Result<()> {
        if n > self.left { Err(Error::Corrupt(format!("a length of {n} bytes runs past the end of the file ({} left): truncated or damaged", self.left))) } else { Ok(()) }
    }

    fn read_exact(&mut self, b: &mut [u8]) -> Result<()> {
        self.check_left(b.len() as u64)?;
        self.inner.read_exact(b)?;
        self.left -= b.len() as u64;
        self.crc.update(b);
        Ok(())
    }

    fn take(&mut self, n: u64) -> Result<Vec<u8>> {
        self.check_left(n)?;
        let mut b = vec![0u8; n as usize];
        self.read_exact(&mut b)?;
        Ok(b)
    }

    fn u32(&mut self) -> Result<u32> {
        let mut b = [0u8; 4];
        self.read_exact(&mut b)?;
        Ok(u32::from_le_bytes(b))
    }

    fn u64(&mut self) -> Result<u64> {
        let mut b = [0u8; 8];
        self.read_exact(&mut b)?;
        Ok(u64::from_le_bytes(b))
    }
}

fn with_suffix(path: &Path, suffix: &str) -> PathBuf {
    let mut p = path.as_os_str().to_owned();
    p.push(suffix);
    p.into()
}

/// `<path>.prev`, the checkpoint before the current one.
pub fn prev_path(path: &Path) -> PathBuf {
    with_suffix(path, ".prev")
}

/// `<path>.tmp`, the file being written.
pub fn tmp_path(path: &Path) -> PathBuf {
    with_suffix(path, ".tmp")
}

/// Write `ck` to `path` atomically: refuse a non-finite state (the current and previous files stay), write
/// `<path>.tmp` and sync it, rename the current file to `<path>.prev`, rename the new one into place and sync the
/// folder. A crash at any point leaves a readable current file, or only `.prev`, which [`load`] then uses.
pub fn save(ck: &Checkpoint, path: &Path) -> Result<()> {
    if let Some((name, i)) = ck.non_finite() {
        return Err(Error::Refused(format!("section `{name}` is not finite at index {i}: not written; {} and its .prev kept", path.display())));
    }
    let dir = path.parent().filter(|d| !d.as_os_str().is_empty());
    if let Some(d) = dir {
        std::fs::create_dir_all(d)?;
    }
    let tmp = tmp_path(path);
    let file = std::fs::File::create(&tmp)?;
    let mut w = BufWriter::with_capacity(1 << 22, file);
    let written = ck.write_to(&mut w).and_then(|_| w.into_inner().map_err(|e| Error::Io(e.into_error()))?.sync_all().map_err(Error::Io));
    if let Err(e) = written {
        let _ = std::fs::remove_file(&tmp);
        return Err(e);
    }
    if path.exists() {
        std::fs::rename(path, prev_path(path))?;
    }
    std::fs::rename(&tmp, path)?;
    // make the renames durable (not possible on every platform; a failure here loses nothing already written)
    if let Ok(d) = std::fs::File::open(dir.unwrap_or(Path::new("."))) {
        let _ = d.sync_all();
    }
    Ok(())
}

/// Read one checkpoint file (no fallback).
pub fn read(path: &Path, known: &dyn Fn(&str) -> bool) -> Result<Checkpoint> {
    let f = std::fs::File::open(path)?;
    let size = f.metadata()?.len();
    Checkpoint::read_from(&mut BufReader::with_capacity(1 << 22, f), size, known).map_err(|e| match e {
        Error::Corrupt(m) => Error::Corrupt(format!("{}: {m}", path.display())),
        Error::Refused(m) => Error::Refused(format!("{}: {m}", path.display())),
        e => e,
    })
}

/// Which file [`load`] used.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Source {
    /// The current file, `<path>`.
    Current,
    /// The previous file, `<path>.prev` (the current one was damaged or missing).
    Previous,
}

/// Load the checkpoint at `path`: `None` if neither `path` nor `<path>.prev` exists. A damaged current file
/// ([`Error::Corrupt`]) falls back to `.prev` with a log line; a current file that is intact but refused is not
/// replaced by an older one (the error is returned).
pub fn load(path: &Path, known: &dyn Fn(&str) -> bool, log: &mut dyn FnMut(&str)) -> Result<Option<(Checkpoint, Source)>> {
    let prev = prev_path(path);
    if path.exists() {
        match read(path, known) {
            Ok(ck) => return Ok(Some((ck, Source::Current))),
            Err(Error::Corrupt(m)) if prev.exists() => log(&format!("checkpoint damaged ({m}); falling back to {}", prev.display())),
            Err(e) => return Err(e),
        }
    } else if prev.exists() {
        log(&format!("{} missing (interrupted while saving?); using {}", path.display(), prev.display()));
    }
    if prev.exists() {
        return Ok(Some((read(&prev, known)?, Source::Previous)));
    }
    Ok(None)
}

/// Remove a checkpoint, its `.prev` and a leftover `.tmp` (after the run's results are written).
pub fn remove(path: &Path) {
    #[cfg(test)]
    crate::run::output::order::note("removed", path);
    for p in [path.to_path_buf(), prev_path(path), tmp_path(path)] {
        let _ = std::fs::remove_file(p);
    }
}

#[cfg(test)]
mod tests;
