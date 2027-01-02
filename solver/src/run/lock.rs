//! One process at a time computes the run `name` in a folder: two would write the same output and the same checkpoints, and one result would be lost.
//!
//! The lock is the operating system's, on the file `checkpoints/<name>.lock`. It ends with the process, however that ends, so a run that was killed can be
//! started again at once. The file itself stays: removing it would let two processes each hold a lock of their own.

use std::fs::{File, TryLockError};
use std::path::Path;

/// The right to compute a run, until it is dropped.
#[derive(Debug)]
pub struct Lock {
    _file: File,
    /// Why there is no lock: some file systems have none. The run goes on without.
    pub missing: Option<String>,
}

impl Lock {
    /// Take the lock at `path` for the run `name` in `folder`, or say that another process has it.
    pub fn take(path: &Path, name: &str, folder: &Path) -> crate::Result<Self> {
        let io = |e: std::io::Error| crate::Error::io(path.display(), &e);
        let file = File::options().create(true).truncate(false).write(true).open(path).map_err(io)?;
        let missing = match file.try_lock() {
            Ok(()) => None,
            Err(TryLockError::WouldBlock) => {
                let message = format!(
                    "another process is computing the run {name} in {} (it holds {}): wait until it has ended, or give another folder (roemer run --out) or file name",
                    folder.display(),
                    path.display()
                );
                return Err(crate::Error::Io { message, kind: std::io::ErrorKind::WouldBlock });
            }
            Err(TryLockError::Error(e)) => Some(format!("warning: {} cannot be locked ({e}): do not start this run a second time in this folder while it is computed", path.display())),
        };
        Ok(Self { _file: file, missing })
    }
}

#[cfg(test)]
mod tests {
    use crate::run::begin::Files;

    /// A second run of one name in one folder is refused while the first lives; another name or another folder is not.
    #[test]
    fn a_run_has_one_process() {
        let dir = std::env::temp_dir().join(format!("nr_lock_{}", std::process::id()));
        let first = Files::in_folder(&dir, "a").unwrap();
        assert!(first.lock.missing.is_none());
        let e = Files::in_folder(&dir, "a").unwrap_err();
        assert!(e.contains("another process is computing the run a in") && e.contains("a.lock"), "{e}");
        Files::in_folder(&dir, "b").unwrap();
        Files::in_folder(&dir.join("c"), "a").unwrap();
        drop(first);
        Files::in_folder(&dir, "a").unwrap();
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
