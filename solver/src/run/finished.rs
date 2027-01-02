//! Runs whose output says that they are completed: `roemer run` does not compute them again, and does not replace them without a word.

use super::checkpoint::identity::Identity;
use super::output::RunOutput;
use super::runfile::Input;
use std::path::{Path, PathBuf};

/// What `<out>/<name>.h5` means for a run that is about to begin.
#[derive(Clone, Debug, PartialEq)]
pub enum Before {
    /// No output, or the unfinished one of a run.
    Nothing,
    /// The same run, completed: the reason why it is not computed again.
    Done(String),
    /// The completed output of another run, or one that cannot be read, which this run replaces.
    Replaces(String),
    /// The completed output of a version that does not say its settings: whether it is the same run is not known.
    Unknown(String),
}

fn output(out: &Path, name: &str) -> PathBuf {
    out.join(format!("{name}.h5"))
}

/// The output of a completed run and what it says of its end.
fn completed_output(path: &Path) -> crate::Result<Option<(RunOutput, String)>> {
    let o = RunOutput::read(path)?;
    let result = o.attr("result").filter(|r| r.starts_with("completed")).map(str::to_string);
    Ok(result.map(|r| (o, r)))
}

/// Whether the output of the run `name` says that it is completed.
pub fn completed(out: &Path, name: &str) -> bool {
    matches!(completed_output(&output(out, name)), Ok(Some(_)))
}

/// What the output of `name` in the folder `out` means for a run with the settings `identity` that reads the files `inputs`. `version`:
/// that of the program that asks.
pub fn before(out: &Path, name: &str, identity: &Identity, inputs: &[Input], version: &str) -> crate::Result<Before> {
    let path = output(out, name);
    if !path.exists() {
        return Ok(Before::Nothing);
    }
    let (o, result) = match completed_output(&path) {
        Err(e) => return Ok(Before::Replaces(format!("replaces {}, which cannot be read: {e}", path.display()))),
        Ok(None) => return Ok(Before::Nothing),
        Ok(Some(found)) => found,
    };
    let by = o.attr("version").unwrap_or("an unknown version");
    let Some(then) = Identity::noted(&o) else {
        return Ok(Before::Unknown(format!(
            "{} {result}, computed by roemer {by}, and does not say its settings, so that it may be another run: give another folder with --out, or --rerun to replace it",
            path.display()
        )));
    };
    if !identity.clone().with_inputs(inputs)?.same_run(&then) {
        return Ok(Before::Replaces(format!("replaces {} ({result}, with other settings or input files)", path.display())));
    }
    // (another version may give other numbers for the same file: said, for the reader to decide)
    let by = if by == version { String::new() } else { format!(", computed by roemer {by}") };
    Ok(Before::Done(format!("{} {result} with these settings and input files{by}: skipped (roemer run --rerun computes it again)", path.display())))
}

/// Remove the checkpoint that a completed run kept (`[checkpoint] keep_last`), so that it is computed again from the start and does not
/// go on at its last step.
pub fn forget(out: &Path, name: &str) {
    let path = checkpoint(out, name);
    // (not that of a process which computes the run again now: this one's run is then refused)
    if completed(out, name) && path.exists() && super::lock::Lock::take(&path.with_file_name(format!("{name}.lock")), name, out).is_ok() {
        super::checkpoint::remove(&path);
    }
}

/// The checkpoint that a completed run kept, if there is one: a branch in the same folder would go on from it.
pub fn kept_checkpoint(out: &Path, name: &str) -> Option<PathBuf> {
    let path = checkpoint(out, name);
    (completed(out, name) && path.exists()).then_some(path)
}

fn checkpoint(out: &Path, name: &str) -> PathBuf {
    out.join(format!("checkpoints/{name}.ckpt"))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A completed run is done with the same settings and the same content of its input files, wherever they lie; a changed file, an unfinished
    /// output and one without its settings are told apart.
    #[test]
    fn a_run_is_done_only_with_the_same_settings_and_input_files() {
        let d = std::env::temp_dir().join(format!("nr_finished_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        let file = |name: &str, text: &str| {
            std::fs::write(d.join(name), text).unwrap();
            [Input { key: "initial_data.file".into(), path: d.join(name).display().to_string() }]
        };
        let identity = Identity::default();
        let ask = |inputs: &[Input]| before(&d, "run", &identity, inputs, "1").unwrap();
        let write = |inputs: Option<&[Input]>, result: &str| {
            let mut o = RunOutput::default();
            o.set_attr("version", "1");
            if let Some(i) = inputs {
                identity.clone().with_inputs(i).unwrap().note(&mut o);
            }
            o.set_attr("result", result);
            o.write(&output(&d, "run")).unwrap();
        };
        let data = file("a.values", "1 2 3");
        assert_eq!(ask(&data), Before::Nothing);
        write(Some(&data), "completed to t = 1");
        assert!(matches!(ask(&data), Before::Done(w) if w.contains("skipped")));
        assert!(matches!(ask(&file("elsewhere.values", "1 2 3")), Before::Done(_)));
        assert!(matches!(ask(&file("a.values", "1 2 4")), Before::Replaces(w) if w.contains("other settings or input files")));
        assert!(before(&d, "run", &identity, &[Input { key: "initial_data.file".into(), path: "gone.values".into() }], "1").is_err());
        write(Some(&data), "failed at t = 0.5");
        assert_eq!(ask(&data), Before::Nothing);
        write(None, "completed to t = 1");
        assert!(matches!(ask(&data), Before::Unknown(w) if w.contains("does not say its settings")));
        let _ = std::fs::remove_dir_all(&d);
    }
}
