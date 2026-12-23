//! The outputs of one `roemer run`: every run file's is its own.

use std::path::{Path, PathBuf};

/// Two different run files whose outputs would have one path (`OUT/<name>.h5`) are refused: the later run would replace
/// the earlier one's output, or resume its checkpoint. The same file given twice is left as it was.
pub(super) fn distinct(files: &[PathBuf], out: &Path) -> Result<(), String> {
    let same_file = |a: &Path, b: &Path| a == b || matches!((a.canonicalize(), b.canonicalize()), (Ok(x), Ok(y)) if x == y);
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
