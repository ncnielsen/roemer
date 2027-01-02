//! Roemer's cluster, run as `roemer cluster …` ([`main_with`]): runs of numerical-relativity research (or any
//! batch of independent runs built from a git repository) on the machines one has, joined over SSH. A coordinator (this program, on the development machine)
//! hands independent jobs to workers and brings the results back. **Push model:** the coordinator does everything
//! over SSH (keys only, inside the WireGuard network); workers hold no keys and never connect back.
//!
//! State lives in `$ROEMER_CLUSTER_DIR` (default `~/.roemer-cluster`):
//! - `workers.toml`: the machines, e.g.
//!   ```toml
//!   [[worker]]
//!   name = "gpu-box"        # any label
//!   ssh = "gpu"             # an SSH alias; omit for this machine ("local")
//!   kinds = ["cuda", "cpu"] # what it can run
//!   dir = "roemer-cluster"     # working folder on the worker (relative to its home)
//!   slots = 1               # jobs at a time
//!   nice = 10               # optional: priority of the job
//!   cpus = "16-31"          # optional: the job's CPU list (taskset), e.g. the cores a game does not use
//!   env = ["RAYON_NUM_THREADS=8"]  # optional
//!   windows = false         # a Windows worker (PowerShell over SSH); then `affinity` instead of `cpus`:
//!   affinity = "0xFF000000" # CPU mask; with `nice` set the job runs at Idle priority
//!   platform = "linux"      # optional: default "windows" for a Windows worker, else "linux"; workers
//!                           # on one platform must give computationally equivalent results (identical to the last bit)
//!   ```
//! - `jobs/<name>/job.toml`, its `inputs/`, its `state.toml`, and after collection `result/`.
//!
//! A job (`job.toml` given to `roemer cluster add`):
//! ```toml
//! name = "gw-ccz4-rho2"
//! commit = "HEAD"         # code version, resolved to a commit when added; "none": no code
//! requires = "cpu"        # cpu | cuda | hip
//! build = "cargo build --release -p roemer"
//! command = "./target/release/roemer testbed gauge-wave-0.1 --rho 2 --out $JOB/out"
//! inputs = []             # files copied into the job folder ($JOB) on the worker
//! priority = 0            # higher first (default 0); ties in the order added
//! after = ["other-job"]   # start only when these jobs are done
//! verify = true           # optional: run it a second time on another worker and compare (below)
//! verify_minutes = 30     # optional: the second run only for 30 minutes (a segment)
//! verify_tolerance = 1e-9 # optional: round-off allowed between platforms (relative to a column's largest value)
//! ```
//! The command runs in the code tree (or in `$JOB` without code); `$JOB` is the job folder on the
//! worker, and everything in it comes back. Builds share one `CARGO_TARGET_DIR` per worker. On a
//! Windows worker the build and the command are PowerShell and the folder is `$env:JOB`; jobs are
//! started through WMI so that they outlive the SSH session, and the build runs under the same
//! etiquette as the job. While a job runs the machine does not go to sleep (the job asks Windows for
//! "system required", as a video player does; nothing in the power settings changes).
//!
//! Commands: `add JOB.toml`, `status`, `dispatch`, `collect`, `run [SECONDS]` (dispatch + collect
//! in a loop until no job is queued or running), `cancel NAME` (a queued job; a running one is
//! stopped on its worker), `retry NAME` (a failed or cancelled job back into the queue), `migrate NAME`
//! (a running job to another worker, resuming from its checkpoints), `verify NAME [MINUTES]
//! [--from-checkpoint]` (a duplicate of a job on another worker), `compare NAME` (compare a job with its
//! duplicate again), `compare DIR DIR` (two result folders).
//!
//! **Verification by duplicates**: a job with `verify = true` (or `roemer
//! cluster verify NAME`) gets a twin `NAME.verify` that runs the same command on a different worker. When both
//! have finished, their outputs are compared value by value: HDF5 series and CSV files, not the checkpoints. The verdict
//! (identical, round-off, differs, inconclusive) is in `status`, in `jobs/NAME/verify.txt` (with the first
//! differing row and the largest difference per series) and in `verify-summary.txt`. A twin with a time limit
//! is a segment: it is stopped after MINUTES and the rows both runs have are compared. `--from-checkpoint` starts
//! the twin from a copy of the running job's folder (its latest checkpoint), so a long run is checked piecewise:
//! the rows that came with the copy are skipped.

mod verify;

use serde::{Deserialize, Serialize};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, ExitCode, Stdio};

#[derive(Deserialize, Clone, Debug)]
#[serde(deny_unknown_fields)]
struct Worker {
    name: String,
    ssh: Option<String>,
    kinds: Vec<String>,
    dir: String,
    #[serde(default = "one")]
    slots: usize,
    nice: Option<i32>,
    cpus: Option<String>,
    #[serde(default)]
    env: Vec<String>,
    #[serde(default)]
    windows: bool,
    affinity: Option<String>,
    /// Workers on one platform give identical results; between platforms the maths library can differ.
    platform: Option<String>,
}

impl Worker {
    fn platform(&self) -> String {
        self.platform.clone().unwrap_or_else(|| if self.windows { "windows" } else { "linux" }.into())
    }
}

fn one() -> usize {
    1
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Workers {
    worker: Vec<Worker>,
}

#[derive(Deserialize, Serialize, Clone, Debug)]
#[serde(deny_unknown_fields)]
struct Job {
    name: String,
    #[serde(default = "head")]
    commit: String,
    #[serde(default = "cpu")]
    requires: String,
    #[serde(default)]
    build: String,
    command: String,
    #[serde(default)]
    inputs: Vec<String>,
    #[serde(default)]
    priority: i64,
    #[serde(default)]
    after: Vec<String>,
    /// Run a duplicate on another worker and compare the results.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    verify: bool,
    /// The duplicate only for this long (a segment).
    #[serde(skip_serializing_if = "Option::is_none")]
    verify_minutes: Option<f64>,
    /// Between platforms: differences up to this, relative to a column's largest magnitude, are round-off.
    #[serde(skip_serializing_if = "Option::is_none")]
    verify_tolerance: Option<f64>,
    /// Set on a duplicate: the job it checks.
    #[serde(skip_serializing_if = "Option::is_none")]
    twin_of: Option<String>,
    /// Set on a duplicate segment: its command is stopped after this many minutes (exit "segment").
    #[serde(skip_serializing_if = "Option::is_none")]
    stop_after_minutes: Option<f64>,
}

fn head() -> String {
    "HEAD".into()
}
fn cpu() -> String {
    "cpu".into()
}

#[derive(Deserialize, Serialize, Clone, Debug, Default)]
struct State {
    /// queued | running | done | failed | cancelled
    status: String,
    /// order of `add`, for ties in priority
    #[serde(default)]
    seq: u64,
    worker: Option<String>,
    /// after a migration: the worker the job left (not chosen again)
    #[serde(default)]
    avoid: Option<String>,
    /// how often the job has been moved
    #[serde(default)]
    moves: u32,
    started: Option<String>,
    finished: Option<String>,
    exit: Option<String>,
}

/// Base64 of the UTF-16LE bytes of a PowerShell script (for `powershell -EncodedCommand`).
fn ps_encode(script: &str) -> String {
    const T: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let bytes: Vec<u8> = script.encode_utf16().flat_map(|u| u.to_le_bytes()).collect();
    let mut out = String::with_capacity(bytes.len() * 4 / 3 + 4);
    for ch in bytes.chunks(3) {
        let b = [ch[0], *ch.get(1).unwrap_or(&0), *ch.get(2).unwrap_or(&0)];
        let n = (b[0] as u32) << 16 | (b[1] as u32) << 8 | b[2] as u32;
        for k in 0..4 {
            if k <= ch.len() {
                out.push(T[(n >> (18 - 6 * k) & 63) as usize] as char);
            } else {
                out.push('=');
            }
        }
    }
    out
}

fn win_path(p: &str) -> String {
    p.replace('/', "\\")
}

/// The state folder: `$ROEMER_CLUSTER_DIR`, else `~/.roemer-cluster`.
fn cluster_dir() -> PathBuf {
    std::env::var_os("ROEMER_CLUSTER_DIR").map_or_else(|| PathBuf::from(std::env::var("HOME").unwrap_or_else(|_| ".".into())).join(".roemer-cluster"), PathBuf::from)
}

fn now() -> String {
    let out = Command::new("date").arg("+%Y-%m-%d %H:%M:%S").output();
    out.map(|o| String::from_utf8_lossy(&o.stdout).trim().to_string()).unwrap_or_default()
}

fn read_toml<T: for<'de> Deserialize<'de>>(p: &Path) -> Result<T, String> {
    let s = std::fs::read_to_string(p).map_err(|e| format!("{}: {e}", p.display()))?;
    toml::from_str(&s).map_err(|e| format!("{}: {e}", p.display()))
}

fn write_toml<T: Serialize>(p: &Path, v: &T) -> Result<(), String> {
    std::fs::write(p, toml::to_string(v).map_err(|e| e.to_string())?).map_err(|e| format!("{}: {e}", p.display()))
}

/// Run a bash script on the worker (locally or over SSH); the script goes over stdin, so nothing
/// needs quoting. Returns stdout.
fn on(w: &Worker, script: &str, stdin_extra: Option<&[u8]>) -> Result<String, String> {
    if w.windows {
        let alias = w.ssh.as_deref().ok_or("a Windows worker needs `ssh`")?;
        let out = Command::new("ssh")
            .args(["-o", "BatchMode=yes", "-o", "ConnectTimeout=15", alias, "powershell -NoProfile -NonInteractive -ExecutionPolicy Bypass -EncodedCommand", &ps_encode(&format!("$ProgressPreference = 'SilentlyContinue'\n{script}"))])
            .output()
            .map_err(|e| e.to_string())?;
        if !out.status.success() {
            return Err(format!("{}: {}", w.name, String::from_utf8_lossy(&out.stderr).trim()));
        }
        return Ok(String::from_utf8_lossy(&out.stdout).replace('\r', ""));
    }
    let mut cmd = match &w.ssh {
        Some(alias) => {
            let mut c = Command::new("ssh");
            c.args(["-o", "BatchMode=yes", "-o", "ConnectTimeout=15", alias, "bash", "-s"]);
            c
        }
        None => {
            let mut c = Command::new("bash");
            c.arg("-s");
            c
        }
    };
    let mut child = cmd.stdin(Stdio::piped()).stdout(Stdio::piped()).stderr(Stdio::piped()).spawn().map_err(|e| e.to_string())?;
    {
        let mut si = child.stdin.take().unwrap();
        si.write_all(script.as_bytes()).map_err(|e| e.to_string())?;
        if let Some(b) = stdin_extra {
            si.write_all(b).map_err(|e| e.to_string())?;
        }
    }
    let out = child.wait_with_output().map_err(|e| e.to_string())?;
    if !out.status.success() {
        return Err(format!("{}: {}", w.name, String::from_utf8_lossy(&out.stderr).trim()));
    }
    Ok(String::from_utf8_lossy(&out.stdout).to_string())
}

/// Send a tar stream to the worker and unpack it in `dest` (a path relative to the worker's home).
fn send_tar(w: &Worker, tar: &[u8], dest: &str) -> Result<(), String> {
    let mut cmd = match &w.ssh {
        Some(alias) if w.windows => {
            // the default SSH shell on Windows is cmd, which hands stdin to tar unchanged
            let d = win_path(dest);
            let mut c = Command::new("ssh");
            c.args(["-o", "BatchMode=yes", alias, &format!("(if not exist \"{d}\" mkdir \"{d}\") && tar -x -C \"{d}\"")]);
            c
        }
        Some(alias) => {
            let mut c = Command::new("ssh");
            c.args(["-o", "BatchMode=yes", alias, &format!("mkdir -p {dest} && tar -x -C {dest}")]);
            c
        }
        None => {
            let mut c = Command::new("bash");
            c.args(["-c", &format!("cd ~ && mkdir -p {dest} && tar -x -C {dest}")]);
            c
        }
    };
    let mut child = cmd.stdin(Stdio::piped()).stderr(Stdio::piped()).spawn().map_err(|e| e.to_string())?;
    child.stdin.take().unwrap().write_all(tar).map_err(|e| e.to_string())?;
    let out = child.wait_with_output().map_err(|e| e.to_string())?;
    if !out.status.success() {
        return Err(format!("{}: unpacking into {dest}: {}", w.name, String::from_utf8_lossy(&out.stderr).trim()));
    }
    Ok(())
}

/// Fetch the worker's folder `src` (relative to its home) as a tar stream and unpack it in `dest`.
fn fetch_dir(w: &Worker, src: &str, dest: &Path) -> Result<(), String> {
    fetch(w, src, dest, false)
}

/// Fetch the folder of a job that is still running (for a duplicate that starts from its checkpoint): without
/// its logs, unfinished files and exit marks; a file that changes while it is read is no error (checkpoints and
/// outputs are replaced by renaming, so their copies are whole).
fn fetch_snapshot(w: &Worker, src: &str, dest: &Path) -> Result<(), String> {
    fetch(w, src, dest, true)
}

fn fetch(w: &Worker, src: &str, dest: &Path, snapshot: bool) -> Result<(), String> {
    std::fs::create_dir_all(dest).map_err(|e| e.to_string())?;
    let skip = if snapshot { "--exclude=*.log --exclude=*.err --exclude=*.tmp --exclude=exit --exclude=segment-end " } else { "" };
    let tar = match &w.ssh {
        Some(alias) if w.windows => Command::new("ssh").args(["-o", "BatchMode=yes", alias, &format!("tar -c {skip}-C \"{}\" .", win_path(src))]).output(),
        Some(alias) => Command::new("ssh").args(["-o", "BatchMode=yes", alias, &format!("tar -c {skip}-C {src} .")]).output(),
        None => Command::new("bash").args(["-c", &format!("cd ~ && tar -c {skip}-C {src} .")]).output(),
    }
    .map_err(|e| e.to_string())?;
    // GNU tar exits 1 when a file changed while it was read
    let changed = snapshot && !w.windows && tar.status.code() == Some(1);
    if !tar.status.success() && !changed {
        return Err(format!("{}: {}", w.name, String::from_utf8_lossy(&tar.stderr).trim()));
    }
    let mut un = Command::new("tar").args(["-x", "-C"]).arg(dest).stdin(Stdio::piped()).spawn().map_err(|e| e.to_string())?;
    un.stdin.take().unwrap().write_all(&tar.stdout).map_err(|e| e.to_string())?;
    if !un.wait().map_err(|e| e.to_string())?.success() {
        return Err("unpacking the result".into());
    }
    Ok(())
}

fn jobs(dir: &Path) -> Vec<(PathBuf, Job, State)> {
    let mut v = Vec::new();
    if let Ok(rd) = std::fs::read_dir(dir.join("jobs")) {
        for e in rd.flatten() {
            let p = e.path();
            if let (Ok(j), Ok(s)) = (read_toml::<Job>(&p.join("job.toml")), read_toml::<State>(&p.join("state.toml"))) {
                v.push((p, j, s));
            }
        }
    }
    v.sort_by(|a, b| a.0.cmp(&b.0));
    v
}

/// The jobs that [`jobs`] leaves out, because their files cannot be read: one reason each.
fn unreadable(dir: &Path) -> Vec<String> {
    let folders = std::fs::read_dir(dir.join("jobs")).into_iter().flatten().flatten().map(|e| e.path()).filter(|p| p.is_dir());
    let mut v: Vec<String> = folders.filter_map(|p| read_toml::<Job>(&p.join("job.toml")).map(|_| ()).and_then(|_| read_toml::<State>(&p.join("state.toml")).map(|_| ())).err()).collect();
    v.sort();
    v
}

fn add(dir: &Path, spec: &Path) -> Result<(), String> {
    let mut job: Job = read_toml(spec)?;
    if job.commit != "none" {
        let out = Command::new("git").args(["rev-parse", &job.commit]).output().map_err(|e| e.to_string())?;
        if !out.status.success() {
            let why = String::from_utf8_lossy(&out.stderr);
            return Err(if why.contains("not a git repository") {
                format!("job {}: run roemer cluster add inside the git repository whose code the job builds (or set commit = \"none\")", job.name)
            } else {
                format!("unknown commit {}", job.commit)
            });
        }
        job.commit = String::from_utf8_lossy(&out.stdout).trim().to_string();
    }
    let jd = dir.join("jobs").join(&job.name);
    if jd.exists() {
        return Err(format!("job {} exists", job.name));
    }
    std::fs::create_dir_all(jd.join("inputs")).map_err(|e| e.to_string())?;
    let base = spec.parent().unwrap_or(Path::new("."));
    for i in &job.inputs {
        let src = base.join(i);
        let name = Path::new(i).file_name().ok_or("input without a file name")?;
        std::fs::copy(&src, jd.join("inputs").join(name)).map_err(|e| format!("{}: {e}", src.display()))?;
    }
    write_toml(&jd.join("job.toml"), &job)?;
    let seq = jobs(dir).iter().map(|(_, _, s)| s.seq).max().map_or(0, |m| m + 1);
    write_toml(&jd.join("state.toml"), &State { status: "queued".into(), seq, ..Default::default() })?;
    println!("queued {} (commit {}, requires {})", job.name, &job.commit[..job.commit.len().min(10)], job.requires);
    if job.verify {
        add_twin(dir, &job, job.verify_minutes, None)?;
    }
    Ok(())
}

/// The name of a job's duplicate.
fn twin_name(name: &str) -> String {
    format!("{name}.verify")
}

/// Queue the duplicate of `job`: the same code, command and inputs, on another worker; with
/// `minutes`, stopped after that long (a segment). With `seed` (the running job's worker), it starts from a copy
/// of the job's folder, i.e. from its latest checkpoint, and the rows of that copy are skipped in the comparison.
fn add_twin(dir: &Path, job: &Job, minutes: Option<f64>, seed: Option<&Worker>) -> Result<(), String> {
    let name = twin_name(&job.name);
    let td = dir.join("jobs").join(&name);
    if td.exists() {
        return Err(format!("{} already has a duplicate ({name}); `roemer cluster retry {name}` runs it again", job.name));
    }
    let twin = Job { name: name.clone(), verify: false, verify_minutes: None, twin_of: Some(job.name.clone()), stop_after_minutes: minutes, ..job.clone() };
    std::fs::create_dir_all(td.join("inputs")).map_err(|e| e.to_string())?;
    let inputs = dir.join("jobs").join(&job.name).join("inputs");
    for e in std::fs::read_dir(&inputs).map_err(|e| format!("{}: {e}", inputs.display()))?.flatten() {
        std::fs::copy(e.path(), td.join("inputs").join(e.file_name())).map_err(|e| e.to_string())?;
    }
    if let Some(w) = seed {
        let moved = td.join("moved");
        fetch_snapshot(w, &format!("{}/jobs/{}", w.dir, job.name), &moved)?;
        // the rows each series already has in the copy: computed by the job, not by its duplicate
        let mut seeded = std::collections::BTreeMap::new();
        for (rel, p) in verify::output_files(&moved) {
            for (series, t) in verify::read_tables(&p)? {
                seeded.insert(format!("{rel} {series}").trim_end().to_string(), t.rows.len());
            }
        }
        write_toml(&td.join("seeded.toml"), &seeded)?;
    }
    write_toml(&td.join("job.toml"), &twin)?;
    let seq = jobs(dir).iter().map(|(_, _, s)| s.seq).max().map_or(0, |m| m + 1);
    write_toml(&td.join("state.toml"), &State { status: "queued".into(), seq, ..Default::default() })?;
    let how = match (minutes, seed) {
        (Some(m), Some(_)) => format!(", {m} minutes from the latest checkpoint"),
        (Some(m), None) => format!(", the first {m} minutes"),
        (None, Some(_)) => ", from the latest checkpoint to the end".into(),
        (None, None) => String::new(),
    };
    println!("queued {name} (a duplicate of {} on another worker{how})", job.name);
    Ok(())
}

/// Make sure the worker has the code of `commit` (cached per commit).
fn ship_code(w: &Worker, commit: &str) -> Result<(), String> {
    let dest = format!("{}/src/{commit}", w.dir);
    let check = if w.windows {
        format!("if (Test-Path (Join-Path $HOME '{dest}/.complete')) {{ 'yes' }}")
    } else {
        format!("cd ~ && test -f {dest}/.complete && echo yes || true\n")
    };
    if on(w, &check, None)?.trim() == "yes" {
        return Ok(());
    }
    let tar = Command::new("git").args(["archive", "--format=tar", commit]).output().map_err(|e| e.to_string())?;
    if !tar.status.success() {
        return Err(format!("git archive {commit}: {}", String::from_utf8_lossy(&tar.stderr)));
    }
    send_tar(w, &tar.stdout, &dest)?;
    // an archive carries the commit's timestamps; mark the files new so that a build cache from an
    // earlier commit cannot look newer than these sources
    let done = if w.windows {
        format!("$d = Join-Path $HOME '{dest}'; $now = Get-Date; Get-ChildItem -Recurse -File $d | ForEach-Object {{ $_.LastWriteTime = $now }}; New-Item -ItemType File -Force (Join-Path $d '.complete') | Out-Null")
    } else {
        format!("cd ~ && find {dest} -type f -exec touch {{}} + && touch {dest}/.complete\n")
    };
    on(w, &done, None)?;
    Ok(())
}

fn start(w: &Worker, jd: &Path, job: &Job) -> Result<(), String> {
    let jdir = format!("{}/jobs/{}", w.dir, job.name);
    if job.commit != "none" {
        ship_code(w, &job.commit)?;
    }
    // inputs into the job folder
    let tar = Command::new("tar").args(["-c", "-C"]).arg(jd.join("inputs")).arg(".").output().map_err(|e| e.to_string())?;
    send_tar(w, &tar.stdout, &jdir)?;
    // a migrated job: its previous job folder (checkpoints included) goes back in place
    let moved = jd.join("moved");
    if moved.is_dir() {
        let tar = Command::new("tar").args(["-c", "-C"]).arg(&moved).arg(".").output().map_err(|e| e.to_string())?;
        send_tar(w, &tar.stdout, &jdir)?;
    }
    if w.windows {
        return start_windows(w, job, &jdir);
    }
    let prefix = match (&w.nice, &w.cpus) {
        (Some(n), Some(c)) => format!("nice -n {n} taskset -c {c} "),
        (Some(n), None) => format!("nice -n {n} "),
        (None, Some(c)) => format!("taskset -c {c} "),
        (None, None) => String::new(),
    };
    let workdir = if job.commit == "none" { "\"$JOB\"".to_string() } else { format!("\"$HOME/{}/src/{}\"", w.dir, job.commit) };
    let env: String = w.env.iter().map(|e| format!("export {e}\n")).collect();
    let build = if job.build.is_empty() || job.commit == "none" { "true".to_string() } else { job.build.clone() };
    let command = match job.stop_after_minutes {
        None => format!("{prefix}bash \"$JOB/cmd.sh\" > \"$JOB/run.log\" 2>&1\necho $? > \"$JOB/exit\"\n"),
        // a segment: after the time limit the command and everything it started are stopped (inside this process
        // group, so cancel and migrate still reach them) and the exit is "segment"
        Some(m) => format!(
            "{prefix}bash \"$JOB/cmd.sh\" > \"$JOB/run.log\" 2>&1 &\nc=$!\ntree() {{ for k in $(pgrep -P $1); do tree $k; done; echo $1; }}\n( sleep {secs}; touch \"$JOB/segment-end\"; kill -TERM $(tree $c) 2> /dev/null ) &\ntimer=$!\nwait $c\nrc=$?\nkill $timer 2> /dev/null\nif [ -f \"$JOB/segment-end\" ]; then echo segment; else echo $rc; fi > \"$JOB/exit\"\n",
            secs = (m * 60.0).round().max(1.0) as u64
        ),
    };
    // the job's own scripts, written on the worker: run.sh (build, then the command under the
    // worker's etiquette) and cmd.sh (the command as given), so nothing needs nested quoting
    let script = format!(
        "set -e\ncd ~\nmkdir -p {jdir}/out\ncat > {jdir}/cmd.sh <<'ROEMER_CLUSTER_CMD'\n{cmd}\nROEMER_CLUSTER_CMD\ncat > {jdir}/run.sh <<ROEMER_CLUSTER_RUN\n#!/bin/bash\nexport JOB=\"\\$HOME/{jdir}\"\nexport CARGO_TARGET_DIR=\"\\$HOME/{wdir}/target\"\n{env}cd {workdir}\n( {build} ) > \"\\$JOB/build.log\" 2>&1 || {{ echo build-failed > \"\\$JOB/exit\"; exit 0; }}\n{command}ROEMER_CLUSTER_RUN\nrm -f {jdir}/exit {jdir}/segment-end\nnohup setsid bash {jdir}/run.sh > /dev/null 2>&1 < /dev/null &\necho started\n",
        cmd = job.command,
        wdir = w.dir,
        workdir = workdir.replace('$', "\\$"),
        command = command.replace('$', "\\$"),
    );
    on(w, &script, None)?;
    Ok(())
}

/// A Windows worker: run.ps1 builds and runs the job under the worker's etiquette (Idle priority,
/// CPU mask; both are inherited by the processes it starts) and writes the exit code; it is started
/// through WMI, so it is not part of the SSH session and survives its end.
fn start_windows(w: &Worker, job: &Job, jdir: &str) -> Result<(), String> {
    let workdir = if job.commit == "none" { "$env:JOB".to_string() } else { format!("(Join-Path $HOME '{}/src/{}')", w.dir, job.commit) };
    let env: String = w
        .env
        .iter()
        .filter_map(|e| e.split_once('='))
        .map(|(k, v)| if k == "PATH_PREPEND" { format!("$env:Path = '{v}' + ';' + $env:Path\n") } else { format!("$env:{k} = '{v}'\n") })
        .collect();
    let build = if job.build.is_empty() || job.commit == "none" { "exit 0".to_string() } else { job.build.clone() };
    let idle = w.nice.is_some();
    let mask = w.affinity.clone().unwrap_or_default();
    let polite = format!(
        "function Run-Polite($file, $log, $limit = 0) {{\n  $p = Start-Process powershell -ArgumentList '-NoProfile','-ExecutionPolicy','Bypass','-File',$file -PassThru -NoNewWindow -RedirectStandardOutput $log -RedirectStandardError ($log + '.err')\n  $null = $p.Handle  # without this the exit code is lost\n  {prio}\n  {aff}\n  if ($limit -gt 0 -and -not $p.WaitForExit($limit)) {{ taskkill /F /T /PID $p.Id | Out-Null; $p.WaitForExit(); return 'segment' }}\n  $p.WaitForExit()\n  return $p.ExitCode\n}}\n",
        prio = if idle { "try { $p.PriorityClass = 'Idle' } catch {}" } else { "" },
        aff = if mask.is_empty() { String::new() } else { format!("try {{ $p.ProcessorAffinity = [IntPtr][int64]{mask} }} catch {{}}") },
    );
    let script = format!(
        r#"$ErrorActionPreference = 'Stop'
$j = Join-Path $HOME '{jdir}'
New-Item -ItemType Directory -Force (Join-Path $j 'out') | Out-Null
Remove-Item -Force -ErrorAction SilentlyContinue (Join-Path $j 'exit')
Set-Content -Path (Join-Path $j 'cmd.ps1') -Value @'
{cmd}
exit $LASTEXITCODE
'@
Set-Content -Path (Join-Path $j 'build.ps1') -Value @'
{build}
exit $LASTEXITCODE
'@
Set-Content -Path (Join-Path $j 'run.ps1') -Value @'
$env:JOB = Join-Path $HOME '{jdir}'
$env:CARGO_TARGET_DIR = Join-Path $HOME '{wdir}/target'
{env}Set-Location {workdir}
# keep the machine awake while the job runs (no power settings changed; released when this script ends)
Add-Type -Namespace RoemerCluster -Name Power -MemberDefinition '[DllImport("kernel32.dll")] public static extern uint SetThreadExecutionState(uint f);'
[RoemerCluster.Power]::SetThreadExecutionState([uint32]"0x80000001") | Out-Null
{polite}$b = Run-Polite (Join-Path $env:JOB 'build.ps1') (Join-Path $env:JOB 'build.log')
if ($b -ne 0) {{ 'build-failed' | Set-Content (Join-Path $env:JOB 'exit'); exit }}
$r = Run-Polite (Join-Path $env:JOB 'cmd.ps1') (Join-Path $env:JOB 'run.log') {limit}
"$r" | Set-Content (Join-Path $env:JOB 'exit')
'@
$cl = 'powershell -NoProfile -ExecutionPolicy Bypass -File "' + (Join-Path $j 'run.ps1') + '"'
$res = Invoke-CimMethod -ClassName Win32_Process -MethodName Create -Arguments @{{ CommandLine = $cl; CurrentDirectory = $j }}
if ($res.ReturnValue -ne 0) {{ throw "WMI start failed: $($res.ReturnValue)" }}
'started'
"#,
        cmd = job.command,
        wdir = w.dir,
        // a segment: the time limit in milliseconds
        limit = job.stop_after_minutes.map_or(0, |m| (m * 60_000.0).round().max(1.0) as u64),
    );
    on(w, &script, None)?;
    Ok(())
}

/// The job a job is compared with: the original of a duplicate, or the duplicate of a job.
fn partner(all: &[(PathBuf, Job, State)], job: &Job) -> Option<String> {
    job.twin_of.clone().or_else(|| {
        let t = twin_name(&job.name);
        all.iter().any(|(_, j, _)| j.name == t).then_some(t)
    })
}

/// Whether worker `w` can take `job` at all: the kind, not the worker the job left (migration), not the worker of
/// the job it is compared with.
fn fits(w: &Worker, job: &Job, st: &State, partner_worker: Option<&String>) -> bool {
    w.kinds.contains(&job.requires) && Some(&w.name) != st.avoid.as_ref() && Some(&w.name) != partner_worker
}

fn dispatch(dir: &Path, workers: &[Worker]) -> Result<usize, String> {
    let all = jobs(dir);
    // where each job runs or ran, so that a job and its duplicate never share a worker
    let mut placed: std::collections::HashMap<String, String> = all.iter().filter_map(|(_, j, s)| s.worker.clone().map(|w| (j.name.clone(), w))).collect();
    let partners: std::collections::HashMap<String, String> = all.iter().filter_map(|(_, j, _)| partner(&all, j).map(|p| (j.name.clone(), p))).collect();
    let mut busy: std::collections::HashMap<String, usize> = Default::default();
    for (_, _, s) in &all {
        if s.status == "running" {
            *busy.entry(s.worker.clone().unwrap_or_default()).or_default() += 1;
        }
    }
    let done: std::collections::HashSet<String> = all.iter().filter(|(_, _, s)| s.status == "done").map(|(_, j, _)| j.name.clone()).collect();
    let mut queued: Vec<_> = all.into_iter().filter(|(_, _, s)| s.status == "queued").collect();
    // highest priority first, then the order added
    queued.sort_by(|a, b| b.1.priority.cmp(&a.1.priority).then(a.2.seq.cmp(&b.2.seq)));
    let mut started = 0;
    for (jd, job, mut st) in queued {
        if !job.after.iter().all(|a| done.contains(a)) {
            continue;
        }
        let partner_worker = partners.get(&job.name).and_then(|p| placed.get(p)).cloned();
        let Some(w) = workers.iter().find(|w| fits(w, &job, &st, partner_worker.as_ref()) && busy.get(&w.name).copied().unwrap_or(0) < w.slots) else {
            continue;
        };
        match start(w, &jd, &job) {
            Ok(()) => {
                st.status = "running".into();
                st.worker = Some(w.name.clone());
                st.started = Some(now());
                write_toml(&jd.join("state.toml"), &st)?;
                let _ = std::fs::remove_dir_all(jd.join("moved"));
                *busy.entry(w.name.clone()).or_default() += 1;
                placed.insert(job.name.clone(), w.name.clone());
                started += 1;
                println!("{} → {}", job.name, w.name);
            }
            Err(e) => eprintln!("{}: not started on {}: {e}", job.name, w.name),
        }
    }
    Ok(started)
}

fn collect(dir: &Path, workers: &[Worker]) -> Result<usize, String> {
    let mut n = 0;
    for (jd, job, mut st) in jobs(dir).into_iter().filter(|(_, _, s)| s.status == "running") {
        let Some(w) = workers.iter().find(|w| Some(&w.name) == st.worker.as_ref()) else { continue };
        let jdir = format!("{}/jobs/{}", w.dir, job.name);
        let probe = if w.windows {
            format!("Get-Content -ErrorAction SilentlyContinue (Join-Path $HOME '{jdir}/exit')")
        } else {
            format!("cat ~/{jdir}/exit 2>/dev/null || true\n")
        };
        let exit = match on(w, &probe, None) {
            Ok(s) => s.trim().to_string(),
            Err(e) => {
                eprintln!("{}: {e}", job.name);
                continue;
            }
        };
        if exit.is_empty() {
            continue;
        }
        fetch_dir(w, &jdir, &jd.join("result"))?;
        // a duplicate segment stopped at its time limit has done what it should
        st.status = if exit == "0" || exit == "segment" { "done" } else { "failed" }.into();
        st.exit = Some(exit);
        st.finished = Some(now());
        write_toml(&jd.join("state.toml"), &st)?;
        println!("{}: {} on {} (exit {})", job.name, st.status, w.name, st.exit.as_deref().unwrap_or(""));
        n += 1;
    }
    compare_ready(dir, workers);
    Ok(n)
}

/// Compare every job whose duplicate and itself have finished and that has no report yet.
fn compare_ready(dir: &Path, workers: &[Worker]) {
    let all = jobs(dir);
    let finished = |name: &str| all.iter().any(|(_, j, s)| j.name == name && (s.status == "done" || s.status == "failed"));
    for (_, j, _) in &all {
        let Some(orig) = &j.twin_of else { continue };
        if finished(&j.name) && finished(orig) && !dir.join("jobs").join(orig).join("verify.txt").exists()
            && let Err(e) = compare_pair(dir, workers, orig)
        {
            eprintln!("{orig}: comparison with {}: {e}", j.name);
        }
    }
}

/// Compare a job with its duplicate: `jobs/NAME/verify.txt` (the verdict, then one line per
/// series) and the cluster's `verify-summary.txt` (one line per verified job).
fn compare_pair(dir: &Path, workers: &[Worker], name: &str) -> Result<verify::Verdict, String> {
    use verify::Verdict;
    let (jd, job, st) = find_job(dir, name)?;
    let (td, _, ts) = find_job(dir, &twin_name(name)).map_err(|_| format!("{name} has no duplicate (roemer cluster verify {name})"))?;
    for (n, s) in [(name.to_string(), &st), (twin_name(name), &ts)] {
        if s.status != "done" && s.status != "failed" {
            return Err(format!("{n} is {}", s.status));
        }
    }
    let worker = |s: &State| s.worker.clone().unwrap_or_default();
    let platform = |s: &State| workers.iter().find(|w| Some(&w.name) == s.worker.as_ref()).map_or("unknown".to_string(), Worker::platform);
    let (pa, pb) = (platform(&st), platform(&ts));
    let segment = ts.exit.as_deref() == Some("segment");
    let tol = job.verify_tolerance.unwrap_or(verify::DEFAULT_TOLERANCE);
    let opts = verify::Options { segment, same_platform: pa == pb, tolerance: tol, seeded: read_toml(&td.join("seeded.toml")).unwrap_or_default() };
    let mut report = verify::compare_dirs(&jd.join("result"), &td.join("result"), &opts);
    if !segment && st.exit != ts.exit {
        report.problems.push(format!("exit {} vs {}", st.exit.as_deref().unwrap_or("?"), ts.exit.as_deref().unwrap_or("?")));
    }
    let verdict = report.verdict(&opts);
    let why = match verdict {
        Verdict::Identical if opts.same_platform => "bit for bit, as on one platform they must be".to_string(),
        Verdict::Identical => "bit for bit, even between platforms".to_string(),
        Verdict::RoundOff => format!("the platforms differ ({pa}, {pb}) and every difference is within {tol:e} of its column's largest value: round-off from the maths library, not an error of the run"),
        Verdict::Differs if opts.same_platform => "on one platform the results must be computationally equivalent (identical to the last bit)".to_string(),
        Verdict::Differs => format!("beyond the round-off allowed between platforms ({tol:e} of a column's largest value), or in structure"),
        Verdict::Inconclusive => "nothing compared (no output rows yet: a segment stopped before its first output?)".to_string(),
    };
    let kind = match (segment, opts.seeded.is_empty()) {
        (true, true) => ", a segment from the start",
        (true, false) => ", a segment from the job's checkpoint",
        (false, false) => ", from the job's checkpoint to the end",
        (false, true) => "",
    };
    let mut text = format!(
        "verdict: {} ({why})\njob:       {name} on {} ({pa}), exit {}\nduplicate: {} on {} ({pb}), exit {}{kind}\n",
        verdict.word(),
        worker(&st),
        st.exit.as_deref().unwrap_or("?"),
        twin_name(name),
        worker(&ts),
        ts.exit.as_deref().unwrap_or("?"),
    );
    for l in report.lines() {
        text += &format!("{l}\n");
    }
    std::fs::write(jd.join("verify.txt"), &text).map_err(|e| e.to_string())?;
    // the cluster's summary: the first line of every report
    let mut summary = String::new();
    for (d, j, _) in jobs(dir) {
        if let Ok(t) = std::fs::read_to_string(d.join("verify.txt")) {
            summary += &format!("{}: {}\n", j.name, t.lines().next().unwrap_or(""));
        }
    }
    std::fs::write(dir.join("verify-summary.txt"), summary).map_err(|e| e.to_string())?;
    println!("{name}: {} ({} vs {}); report in {}", verdict.word(), worker(&st), worker(&ts), jd.join("verify.txt").display());
    Ok(verdict)
}

/// `roemer cluster verify NAME [MINUTES] [--from-checkpoint]`: a duplicate for a job that has none.
fn verify_job(dir: &Path, workers: &[Worker], name: &str, minutes: Option<f64>, from_checkpoint: bool) -> Result<(), String> {
    let (_, job, st) = find_job(dir, name)?;
    if job.twin_of.is_some() {
        return Err(format!("{name} is itself a duplicate"));
    }
    let seed = if from_checkpoint {
        if st.status != "running" {
            return Err(format!("{name} is {}: --from-checkpoint needs a running job", st.status));
        }
        Some(workers.iter().find(|w| Some(&w.name) == st.worker.as_ref()).ok_or("unknown worker")?)
    } else {
        None
    };
    add_twin(dir, &job, minutes, seed)
}

fn find_job(dir: &Path, name: &str) -> Result<(PathBuf, Job, State), String> {
    jobs(dir).into_iter().find(|(_, j, _)| j.name == name).ok_or_else(|| format!("no job {name}"))
}

/// Stop a running job on its worker: the whole process group of run.sh (started with setsid), so the
/// program itself stops too, not only the scripts around it; on Windows the process tree.
fn stop_on_worker(w: &Worker, jdir: &str) -> Result<(), String> {
    if w.windows {
        let pat = win_path(jdir);
        on(w, &format!("Get-CimInstance Win32_Process | Where-Object {{ $_.CommandLine -like '*{pat}*run.ps1*' }} | ForEach-Object {{ taskkill /F /T /PID $_.ProcessId | Out-Null }}"), None)?;
    } else {
        on(w, &format!("for p in $(pgrep -f \"bash {jdir}/run.sh\"); do g=$(ps -o pgid= -p $p | tr -d ' '); [ -n \"$g\" ] && kill -TERM -- -$g; done; sleep 1; true\n"), None)?;
    }
    Ok(())
}

/// Cancel a queued job, or stop a running one on its worker.
fn cancel(dir: &Path, workers: &[Worker], name: &str) -> Result<(), String> {
    let (jd, job, mut st) = find_job(dir, name)?;
    match st.status.as_str() {
        "queued" => {}
        "running" => {
            let w = workers.iter().find(|w| Some(&w.name) == st.worker.as_ref()).ok_or("unknown worker")?;
            stop_on_worker(w, &format!("{}/jobs/{}", w.dir, job.name))?;
        }
        other => return Err(format!("{name} is {other}")),
    }
    st.status = "cancelled".into();
    st.finished = Some(now());
    write_toml(&jd.join("state.toml"), &st)?;
    println!("{name} cancelled");
    Ok(())
}

/// Move a running job to another worker: stop it, fetch its job folder (checkpoints
/// included) and queue it again; the next start, on a different worker, puts the folder back before the
/// command runs, so a resumable program continues from its last checkpoint.
fn migrate(dir: &Path, workers: &[Worker], name: &str) -> Result<(), String> {
    let (jd, job, mut st) = find_job(dir, name)?;
    if st.status != "running" {
        return Err(format!("{name} is {}, not running", st.status));
    }
    let w = workers.iter().find(|w| Some(&w.name) == st.worker.as_ref()).ok_or("unknown worker")?;
    let jdir = format!("{}/jobs/{}", w.dir, job.name);
    stop_on_worker(w, &jdir)?;
    let moved = jd.join("moved");
    let _ = std::fs::remove_dir_all(&moved);
    fetch_dir(w, &jdir, &moved)?;
    let _ = std::fs::remove_file(moved.join("exit"));
    st = State { status: "queued".into(), seq: st.seq, avoid: Some(w.name.clone()), moves: st.moves + 1, ..Default::default() };
    write_toml(&jd.join("state.toml"), &st)?;
    println!("{name}: stopped on {}, folder fetched, queued again (not on {})", w.name, w.name);
    Ok(())
}

/// Put a failed or cancelled job back into the queue (a duplicate also when it is done: to check again).
fn retry(dir: &Path, name: &str) -> Result<(), String> {
    let (jd, job, mut st) = find_job(dir, name)?;
    if st.status != "failed" && st.status != "cancelled" && !(st.status == "done" && job.twin_of.is_some()) {
        return Err(format!("{name} is {}", st.status));
    }
    st = State { status: "queued".into(), seq: st.seq, ..Default::default() };
    let _ = std::fs::remove_dir_all(jd.join("result"));
    // a comparison with this job is out of date
    let _ = std::fs::remove_file(dir.join("jobs").join(job.twin_of.as_deref().unwrap_or(name)).join("verify.txt"));
    // a duplicate that started from a checkpoint now runs from the start
    let _ = std::fs::remove_file(jd.join("seeded.toml"));
    write_toml(&jd.join("state.toml"), &st)?;
    println!("{name} queued again");
    Ok(())
}

fn status(dir: &Path) {
    let all = jobs(dir);
    if all.is_empty() {
        println!("no jobs in {}", dir.display());
    }
    unreadable(dir).iter().for_each(|e| println!("{e}: this job is left out"));
    let twins: std::collections::HashSet<String> = all.iter().filter_map(|(_, j, _)| j.twin_of.clone()).collect();
    for (d, j, s) in all {
        // the verdict of a comparison with its duplicate (roadmap 3y-5)
        let verdict = match std::fs::read_to_string(d.join("verify.txt")) {
            Ok(t) => format!("  verify: {}", t.lines().next().unwrap_or("").trim_start_matches("verdict: ").split(' ').next().unwrap_or("")),
            Err(_) if twins.contains(&j.name) => "  verify: pending".to_string(),
            Err(_) => String::new(),
        };
        println!("{:<28} {:<9} {:<5} {:<12} {} {}{verdict}", j.name, s.status, j.requires, s.worker.unwrap_or_default(), s.started.unwrap_or_default(), s.exit.map(|e| format!("exit {e}")).unwrap_or_default());
    }
}

const USAGE: &str = "usage: roemer cluster add JOB.toml | status | dispatch | collect | run [SECONDS] | cancel NAME | retry NAME | migrate NAME | verify NAME [MINUTES] [--from-checkpoint] | compare NAME | compare DIR DIR  (state in $ROEMER_CLUSTER_DIR, default ~/.roemer-cluster)";

/// Whether a command line is one of [`USAGE`]'s; else what is wrong with it, by name.
fn understood(args: &[String]) -> Result<(), String> {
    let Some(cmd) = args.first().map(String::as_str) else { return Err("no command".into()) };
    let (least, most) = match cmd {
        "status" | "dispatch" | "collect" => (0, 0),
        "add" | "cancel" | "retry" | "migrate" => (1, 1),
        "verify" | "compare" => (1, 2),
        "run" => (0, 1),
        _ => return Err(format!("unknown command '{cmd}'")),
    };
    if let Some(a) = args[1..].iter().find(|a| a.starts_with('-') && !(cmd == "verify" && *a == "--from-checkpoint")) {
        return Err(format!("{cmd}: unknown option '{a}'"));
    }
    let given: Vec<&String> = args[1..].iter().filter(|a| !a.starts_with('-')).collect();
    if given.len() < least {
        return Err(format!("{cmd} needs {}", if cmd == "add" { "a job's file" } else { "a job's name" }));
    }
    if let Some(a) = given.get(most) {
        return Err(format!("{cmd}: unexpected argument '{a}'"));
    }
    if let ("run", Some(s)) = (cmd, given.first()) {
        s.parse::<u64>().map_err(|e| format!("run {s}: the seconds between rounds: {e}"))?;
    }
    if let ("verify", Some(m)) = (cmd, given.get(1)) {
        m.parse::<f64>().map_err(|e| format!("verify {} {m}: the minutes: {e}", given[0]))?;
    }
    Ok(())
}

/// The exit code of `roemer cluster compare`, for scripts: 0 the results agree (between platforms: but for round-off), 1 they differ,
/// 2 nothing could be compared.
fn exit_code(v: verify::Verdict) -> ExitCode {
    use verify::Verdict;
    match v {
        Verdict::Identical | Verdict::RoundOff => ExitCode::SUCCESS,
        Verdict::Differs => ExitCode::FAILURE,
        Verdict::Inconclusive => ExitCode::from(2),
    }
}

/// `roemer cluster compare DIR DIR`: two result folders, strictly (bit for bit).
fn compare_folders(a: &Path, b: &Path) -> Result<verify::Verdict, String> {
    for d in [a, b] {
        if !d.is_dir() {
            return Err(format!("{}: there is no such folder, and nothing was compared; give two folders with results", d.display()));
        }
    }
    let opts = verify::Options::default();
    let r = verify::compare_dirs(a, b, &opts);
    let verdict = r.verdict(&opts);
    println!("verdict: {}", verdict.word());
    r.lines().iter().for_each(|l| println!("{l}"));
    if verdict == verify::Verdict::Inconclusive {
        eprintln!("roemer cluster: nothing was compared: neither folder holds an output (*.h5, *.csv) with rows");
    }
    Ok(verdict)
}

/// The whole of `roemer cluster`: `args` are the words after `cluster` (e.g. `["run", "120"]`).
pub fn main_with(args: Vec<String>) -> ExitCode {
    if args.iter().any(|a| a == "--help" || a == "-h") {
        println!("{USAGE}");
        return ExitCode::SUCCESS;
    }
    if let Err(e) = understood(&args) {
        eprintln!("roemer cluster: {e}\n{USAGE}");
        return ExitCode::from(2);
    }
    let dir = cluster_dir();
    let workers = || -> Result<Vec<Worker>, String> { Ok(read_toml::<Workers>(&dir.join("workers.toml"))?.worker) };
    let mut compared = None;
    let r = match args.first().map(String::as_str) {
        Some("add") if args.len() == 2 => add(&dir, Path::new(&args[1])),
        Some("status") => {
            status(&dir);
            Ok(())
        }
        Some("dispatch") => workers().and_then(|w| dispatch(&dir, &w).map(|_| ())),
        Some("collect") => workers().and_then(|w| collect(&dir, &w).map(|_| ())),
        Some("cancel") if args.len() == 2 => workers().and_then(|w| cancel(&dir, &w, &args[1])),
        Some("retry") if args.len() == 2 => retry(&dir, &args[1]),
        Some("migrate") if args.len() == 2 => workers().and_then(|w| migrate(&dir, &w, &args[1])),
        Some("verify") if args.len() >= 2 => {
            let from_checkpoint = args.iter().any(|a| a == "--from-checkpoint");
            let minutes = args[2..].iter().find(|a| *a != "--from-checkpoint").map(|m| m.parse::<f64>().map_err(|_| format!("minutes: {m}"))).transpose();
            minutes.and_then(|m| workers().and_then(|w| verify_job(&dir, &w, &args[1], m, from_checkpoint)))
        }
        Some("compare") if args.len() == 2 => workers().and_then(|w| compare_pair(&dir, &w, &args[1])).map(|v| compared = Some(v)),
        Some("compare") if args.len() == 3 => compare_folders(Path::new(&args[1]), Path::new(&args[2])).map(|v| compared = Some(v)),
        Some("run") => workers().and_then(|w| {
            let every = args.get(1).and_then(|s| s.parse().ok()).unwrap_or(60u64); // (a number, if given: `understood`)
            loop {
                dispatch(&dir, &w)?;
                collect(&dir, &w)?;
                let all = jobs(&dir);
                let done: std::collections::HashSet<String> = all.iter().filter(|(_, _, s)| s.status == "done").map(|(_, j, _)| j.name.clone()).collect();
                let running = all.iter().any(|(_, _, s)| s.status == "running");
                // queued jobs that can still start (their prerequisites are done or may yet be)
                let blocked = |j: &Job| j.after.iter().any(|a| !done.contains(a) && !all.iter().any(|(_, k, s)| &k.name == a && (s.status == "queued" || s.status == "running")));
                // a worker that can take it, apart from being busy (a duplicate needs a second worker)
                let placeable = |j: &Job, s: &State| {
                    let pw = partner(&all, j).and_then(|p| all.iter().find(|(_, k, _)| k.name == p).and_then(|(_, _, ps)| ps.worker.clone()));
                    w.iter().any(|x| fits(x, j, s, pw.as_ref()))
                };
                let startable = all.iter().any(|(_, j, s)| s.status == "queued" && !blocked(j) && placeable(j, s));
                if !running && !startable {
                    for (_, j, s) in &all {
                        if s.status == "queued" && !j.after.iter().all(|a| done.contains(a)) {
                            println!("{}: waits for a job that will not finish ({:?})", j.name, j.after);
                        } else if s.status == "queued" {
                            println!("{}: no worker can take it (requires {}; a duplicate needs a worker other than its job's)", j.name, j.requires);
                        }
                    }
                    return Ok(());
                }
                std::thread::sleep(std::time::Duration::from_secs(every));
            }
        }),
        _ => Err(USAGE.into()),
    };
    match r {
        Ok(()) => compared.map_or(ExitCode::SUCCESS, exit_code),
        Err(e) => {
            eprintln!("roemer cluster: {e}");
            // (1 says of a comparison that the results differ)
            if args[0] == "compare" { ExitCode::from(2) } else { ExitCode::FAILURE }
        }
    }
}
