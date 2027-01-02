//! The files that a command writes: every run file's output is its own, and none of them is a file that the command reads.

use std::path::{Path, PathBuf};

/// Whether `a` and `b` are one file: the same path, another spelling of it, or a link.
fn same_file(a: &Path, b: &Path) -> bool {
    a == b || matches!((a.canonicalize(), b.canonicalize()), (Ok(x), Ok(y)) if x == y) || two_names(a, b)
}

/// Two names of one file on the disk (a hard link).
#[cfg(unix)]
fn two_names(a: &Path, b: &Path) -> bool {
    use std::os::unix::fs::MetadataExt;
    matches!((a.metadata(), b.metadata()), (Ok(x), Ok(y)) if (x.dev(), x.ino()) == (y.dev(), y.ino()))
}

#[cfg(not(unix))]
fn two_names(_: &Path, _: &Path) -> bool {
    false
}

/// A command's output `to` that is one of the files `read` by the same command is refused, before anything is written; `instead` says
/// what to do.
pub(super) fn not_an_input<'a>(to: &Path, read: impl IntoIterator<Item = &'a Path>, instead: &str) -> Result<(), String> {
    match read.into_iter().find(|r| same_file(to, r)) {
        None => Ok(()),
        Some(r) => {
            let is = if r == to { "is a file that this command reads".into() } else { format!("is the same file as {}, which this command reads", r.display()) };
            Err(format!("nothing written: {} {is}, and the output would replace it; {instead}", to.display()))
        }
    }
}

/// [`not_an_input`] for the run `name` in the folder `out`.
pub(super) fn of_a_run<'a>(out: &Path, name: &str, read: impl IntoIterator<Item = &'a Path>) -> Result<(), String> {
    not_an_input(&out.join(format!("{name}.h5")), read, "give the run another output folder or another name")
}

/// Two different run files whose outputs would have one path (`OUT/<name>.h5`) are refused: the later run would replace
/// the earlier one's output, or resume its checkpoint. The same file given twice is left as it was.
pub(super) fn distinct(files: &[PathBuf], out: &Path) -> Result<(), String> {
    for (i, b) in files.iter().enumerate() {
        let name = super::name_of(b);
        if let Some(a) = files[..i].iter().find(|a| super::name_of(a) == name && !same_file(a, b)) {
            return Err(format!(
                "nothing run: {} and {} would both write {}: rename one of the files, or run them one at a time with --out folders of their own",
                a.display(),
                b.display(),
                out.join(format!("{name}.h5")).display()
            ));
        }
    }
    Ok(())
}
