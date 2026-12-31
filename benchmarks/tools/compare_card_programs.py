"""Which programs for graphics cards differ between two commits, and which files do. It gives the facts for the choice of tests of a small
release (decision D154) and does not make that choice.

    python3 benchmarks/tools/compare_card_programs.py BEFORE AFTER [--out DIR] [--jobs 4] [--target-dir DIR]

BEFORE and AFTER are commits, tags or branches. Each is checked out in a temporary worktree, which is removed at the end, and its own code writes
the text of every program as the run-time compiler would get it, for NVIDIA and for AMD cards. No card and no card compiler are needed; Rust is.

The programs are those of `programs()` in gpu/src/kernel_programs_tests.rs, and each formulation with every other choice of gauge, damping, dissipation
and matter that changes the text of the rates (OPTION_SETS below). In DIR (default: a new temporary folder, which stays):

    before/nvidia/NAME.cu, before/amd/…, after/…    the texts, each with its compiler settings at the top
    diff/nvidia/NAME.diff, …                        what has changed

Exit code: 0 if every program and the compiler settings are the same, 1 if any of them is changed, new or gone, 2 if they could not be compared. The changed
source files do not count for the code. What only a compiler sees (its version, the driver) is not compared.
"""
import argparse
import difflib
import os
import re
import signal
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

BACKENDS = {"nvidia": [], "amd": ["--features", "hip"]}
LIST = "gpu/src/kernel_programs_tests.rs"
STAGES = "gpu/src/stages.rs"
COMPLETE = "kernel_programs_hold_every_kernel"
SOURCES = (".rs", ".cu", ".toml", ".lock", ".py", ".yml", ".sh")

# Added at the end of LIST in the temporary worktree.
WRITER = """
mod compare_card_programs {
    #[test]
    fn write_card_programs() {
        let dir = std::path::PathBuf::from(std::env::var_os("CARD_PROGRAMS_OUT").expect("CARD_PROGRAMS_OUT"));
        let mut all = super::programs();
        all.extend(option_sets());
        for (name, text) in all {
            let file = dir.join(format!("{name}.cu"));
            assert!(!file.exists(), "two programs are called {name}");
            std::fs::write(file, text).unwrap();
        }
    }
%s
}
"""
NO_OPTION_SETS = "    fn option_sets() -> Vec<(String, String)> { Vec::new() }"
# One choice at a time beside the usual ones, for each formulation. The text of the rates does not depend on the kernel around it, so one kernel is enough.
OPTION_SETS = """
    fn option_sets() -> Vec<(String, String)> {
        use roemer_core::fields::complex_scalar::{ComplexScalarField, Potential};
        use roemer_core::fields::proca::ProcaField;
        use roemer_core::spacetime::matter::{Matter, MaxwellCleaning, ScalarField};
        use roemer_core::spacetime::z4c::{DissipationWeight, DriverCoefficient, Formulation, Lapse, RicciGamma, Shift, Z4cParams, Z4C_FIELDS};
        let mut out = Vec::new();
        let vacuum = crate::default_z4c_source();
        for f in Formulation::ALL {
            let usual = Z4cParams::default().with_formulation(f);
            let mut add = |what: &str, source: &str, p: Z4cParams, eps_ko: f64, others: usize| {
                out.push((format!("options_{}_{what}", f.name()), crate::stages::program(source, "z4c_rk4_interior", &p, eps_ko, Z4C_FIELDS + others)));
            };
            add("usual", &vacuum, usual, 0.1, 0);
            add("lapse_harmonic", &vacuum, usual.with_lapse(Lapse::Harmonic), 0.1, 0);
            add("lapse_frozen", &vacuum, usual.with_lapse(Lapse::Frozen), 0.1, 0);
            add("shift_coefficient_one", &vacuum, usual.with_shift(Shift::GammaDriver { eta: 2.0, coefficient: DriverCoefficient::One }), 0.1, 0);
            add("shift_harmonic", &vacuum, usual.with_shift(Shift::Harmonic), 0.1, 0);
            add("shift_frozen", &vacuum, usual.with_shift(Shift::Frozen), 0.1, 0);
            add("damping_divided_by_lapse", &vacuum, usual.with_damping_divided_by_lapse(true), 0.1, 0);
            add("dissipation_none", &vacuum, usual, 0.0, 0);
            add("dissipation_with_shift", &vacuum, usual.with_ko_shift_weight(1.0), 0.1, 0);
            add("dissipation_sqrt_chi", &vacuum, usual.with_dissipation_weight(DissipationWeight::SqrtChi), 0.1, 0);
            if RicciGamma::refused_with(f).is_none() {
                add("ricci_from_metric", &vacuum, usual.with_ricci_gamma(RicciGamma::FromMetric), 0.1, 0);
            }
            add("star", &crate::star_z4c_source(), usual, 0.1, 0);
            add("maxwell", &vacuum, usual, 0.1, 6);
            let (cleaning, boson, proca) = (MaxwellCleaning::new(0.1), ComplexScalarField { potential: Potential::Solitonic { sigma0: 0.2 } }, ProcaField::new(0.4, 1.0));
            add("cleaning", &crate::matter_source(&cleaning), usual, 0.1, cleaning.field_names().len());
            add("complex_scalar", &crate::matter_source(&boson), usual, 0.1, boson.field_names().len());
            add("scalar", &crate::matter_source(&ScalarField), usual, 0.1, ScalarField.field_names().len());
            add("proca", &crate::matter_source(&proca), usual, 0.1, proca.field_names().len());
        }
        out
    }
"""


class CannotCompare(Exception):
    pass


def git(root, *args):
    r = subprocess.run(["git", "-C", str(root), *args], capture_output=True, text=True)
    if r.returncode:
        raise CannotCompare(f"git {' '.join(args)}: {r.stderr.strip()}")
    return r.stdout


def rust_item(text, start, where):
    """The Rust item that begins with `start`, up to its `;` or closing brace, without comments."""
    at = text.find(start)
    if at < 0:
        raise CannotCompare(f"{where} has no `{start}`: this script must learn where the compiler settings are in that commit")
    text = "\n".join(l for l in (re.sub(r"(^|\s)//.*", "", l).rstrip() for l in text[at:].splitlines()) if l)
    depth = 0
    for i, c in enumerate(text):
        depth += (c in "{[(") - (c in "}])")
        if depth == 0 and (c == "}" or c == ";"):
            return text[: i + 1]
    raise CannotCompare(f"{where}: `{start}` has no end")


def settings(tree):
    """The compiler settings of each backend, as the code that hands a program to the compiler states them."""
    device, hip = tree / "gpu/src/device.rs", tree / "gpu/src/hip.rs"
    for f in (device, hip):
        if not f.is_file():
            raise CannotCompare(f"there is no {f.relative_to(tree)}, which holds the compiler settings")
    # a program that goes to a compiler anywhere else would have settings of its own
    elsewhere = [str(f.relative_to(tree)) for f in sorted((tree / "gpu/src").rglob("*.rs")) if f != device and "compile_ptx" in f.read_text()]
    if elsewhere:
        raise CannotCompare(f"NVIDIA's compiler is called outside gpu/src/device.rs too, in {', '.join(elsewhere)}")
    text = device.read_text()
    cuda, amd = text.find("mod cuda {"), text.find("mod hip {")
    if not 0 <= cuda < amd:
        raise CannotCompare("gpu/src/device.rs does not hold `mod cuda` and then `mod hip`, where the compiler settings are looked for")
    cudarc = re.search(r'name = "cudarc"\nversion = "[^"]+"', (tree / "Cargo.lock").read_text())
    if not cudarc:
        raise CannotCompare("Cargo.lock names no version of cudarc, which passes the settings to NVIDIA's compiler")
    where = "gpu/src/device.rs"
    return {
        "nvidia": "\n".join([rust_item(text[cuda:amd], "const KNOWN_ARCHS", where), rust_item(text[cuda:amd], "pub fn compile(", where), cudarc[0]]),
        "amd": "\n".join([rust_item(text[amd:], "pub fn options(", where), rust_item(text[amd:], "pub fn compile(", where),
                          rust_item(hip.read_text(), "pub fn build(", "gpu/src/hip.rs")]),
    }


def programs(tree, commit, backend, out, target, jobs):
    """Writes the programs of the commit checked out in `tree` for one backend; returns {name: text}."""
    out.mkdir(parents=True)
    env = dict(os.environ, CARGO_TARGET_DIR=str(target), CARGO_PROFILE_DEV_LTO="off", CARGO_PROFILE_DEV_DEBUG="0",
               CARD_PROGRAMS_OUT=str(out), CUDA_VISIBLE_DEVICES="", HIP_VISIBLE_DEVICES="")
    # (the second name is the test that every kernel file is in the list: a list with a gap says nothing)
    command = ["cargo", "test", "--locked", "-p", "roemer-gpu", "--lib", f"-j{jobs}", *BACKENDS[backend], "--", "write_card_programs", COMPLETE]
    log = out.parent / f"{backend}.log"
    with log.open("w") as f:
        code = subprocess.run(command, cwd=tree, env=env, stdout=f, stderr=subprocess.STDOUT).returncode
    said = log.read_text()
    if code:
        errors = [l for l in said.splitlines() if re.match(r"error|.*panicked at", l)] or said.splitlines()[-15:]
        raise CannotCompare(f"{commit} does not give its programs for {backend} cards; the whole output is in {log}:\n  " + "\n  ".join(errors[:15]))
    for test in ("write_card_programs", COMPLETE):
        if not re.search(rf"{test} \.\.\. ok", said):
            raise CannotCompare(f"{commit}: the test {test} did not run for {backend} cards; the whole output is in {log}")
    found = {f.stem: f.read_text() for f in sorted(out.glob("*.cu"))}
    if not found or not all(t.strip() for t in found.values()):
        raise CannotCompare(f"{commit}: the list of programs for {backend} cards is empty or holds an empty program ({out})")
    return found


def of_commit(root, commit, out, work, target, jobs):
    """{backend: (settings, {name: text})} of one commit."""
    tree = work / out.name
    try:
        git(root, "worktree", "add", "--detach", str(tree), commit)
        source = tree / LIST
        if not source.is_file():
            raise CannotCompare(f"there is no {LIST}, the list of the card programs (it came with 0.15)")
        text = source.read_text()
        for needed in ("fn programs() -> Vec<(String, String)>", f"fn {COMPLETE}()"):
            if needed not in text:
                raise CannotCompare(f"{LIST} has no `{needed}`")
        if 'name = "roemer-gpu"' not in (tree / "gpu/Cargo.toml").read_text():
            raise CannotCompare("the crate in gpu/ is not called roemer-gpu (it has that name since 0.16.1)")
        options = (tree / STAGES).is_file()
        if not options:
            print(f"  {commit[:8]} has no {STAGES}: only the programs of its own list, no sets of options")
        source.write_text(text + WRITER % (OPTION_SETS if options else NO_OPTION_SETS))
        said = settings(tree)
        result = {}
        for backend in BACKENDS:
            print(f"  {commit[:8]}, {backend}: ", end="", flush=True)
            texts = programs(tree, commit[:8], backend, out / backend, target, jobs)
            header = "".join(f"// {l}\n" for l in said[backend].splitlines())
            for name, t in texts.items():
                (out / backend / f"{name}.cu").write_text(f"// compiler settings:\n{header}\n{t}")
            print(f"{len(texts)} programs", flush=True)
            result[backend] = (said[backend], texts)
        return result
    except CannotCompare as e:
        raise CannotCompare(f"commit {commit[:8]}: {e}") from None
    finally:
        if tree.exists():
            subprocess.run(["git", "-C", str(root), "worktree", "remove", "--force", str(tree)], check=True)


def compare(before, after):
    """(same, changed, new, gone), each a sorted list of names."""
    both = sorted(before.keys() & after.keys())
    return ([n for n in both if before[n] == after[n]], [n for n in both if before[n] != after[n]],
            sorted(after.keys() - before.keys()), sorted(before.keys() - after.keys()))


def difference(before, after):
    """The lines of a diff, how many lines are new and how many gone."""
    d = list(difflib.unified_diff(before.splitlines(), after.splitlines(), "before", "after", lineterm=""))
    return d, sum(l.startswith("+") for l in d[2:]), sum(l.startswith("-") for l in d[2:])


def report(before, after, out):
    """Prints the comparison of all backends; True if everything is the same."""
    alike = True
    for backend in BACKENDS:
        (s0, p0), (s1, p1) = before[backend], after[backend]
        same, changed, new, gone = compare(p0, p1)
        print(f"\n{backend}: {len(same)} programs the same, {len(changed)} changed, {len(new)} new, {len(gone)} gone; compiler settings {'the same' if s0 == s1 else 'CHANGED'}")
        folder = out / "diff" / backend
        folder.mkdir(parents=True)
        if s0 != s1:
            print("  the settings hold for every program:")
            print("\n".join(f"    {l}" for l in difference(s0, s1)[0][2:]))
        for name in changed:
            lines, plus, minus = difference(p0[name], p1[name])
            (folder / f"{name}.diff").write_text("\n".join(lines) + "\n")
            print(f"  changed  {name}  (+{plus} −{minus} lines)")
        for word, names in (("new", new), ("gone", gone)):
            for name in names:
                print(f"  {word:<7}  {name}")
        alike &= s0 == s1 and not (changed or new or gone)
    return alike


def files(root, before, after):
    """Prints the files that differ: sources one by one, others by number."""
    rows = [l.split("\t") for l in git(root, "diff", "--name-status", "--no-renames", before, after).splitlines()]
    sources = [r for r in rows if r[1].endswith(SOURCES)]
    print(f"\nchanged files: {len(rows)}, of them {len(sources)} sources ({', '.join(SOURCES)})")
    for status, name in sources:
        print(f"  {status}  {name}")
    others = Counter(str(Path(r[1]).parent) for r in rows if r not in sources)
    for folder, n in sorted(others.items()):
        print(f"  {n} other{'s' if n > 1 else ''} in {folder}/")


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("before")
    a.add_argument("after")
    a.add_argument("--out", type=Path, help="folder for the texts and differences; must not exist or be empty (default: a new temporary folder)")
    a.add_argument("--jobs", type=int, default=4, help="threads of the compiler (default 4)")
    a.add_argument("--target-dir", type=Path, help="Rust's build folder, to keep for the next comparison (default: a temporary one)")
    o = a.parse_args()
    # an end from outside removes the worktrees too
    signal.signal(signal.SIGTERM, lambda *_: sys.exit(2))
    try:
        root = Path(git(Path(__file__).parent, "rev-parse", "--show-toplevel").strip())
        commits = [git(root, "rev-parse", "--verify", f"{c}^{{commit}}").strip() for c in (o.before, o.after)]
        out = o.out.resolve() if o.out else Path(tempfile.mkdtemp(prefix="card_programs_"))
        if out.is_dir() and any(out.iterdir()):
            raise CannotCompare(f"{out} is not empty")
        for word, name, c in zip(("before", "after"), (o.before, o.after), commits):
            print(f"{word}: {name} = {git(root, 'log', '-1', '--format=%h %s', c).strip()}")
        if git(root, "status", "--porcelain", "--untracked-files=no"):
            print("note: this working tree has changes that are in no commit; they are not compared")
        with tempfile.TemporaryDirectory(prefix="card_programs_work_") as work:
            work = Path(work)
            target = o.target_dir.resolve() if o.target_dir else work / "target"
            before, after = (of_commit(root, c, out / word, work, target, o.jobs) for word, c in zip(("before", "after"), commits))
        alike = report(before, after, out)
        files(root, *commits)
        print(f"\ntexts and differences: {out}")
        print("every card program and the compiler settings are the same" if alike else "card programs or compiler settings differ")
        return 0 if alike else 1
    except CannotCompare as e:
        print(f"\nNOT COMPARED: {e}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
