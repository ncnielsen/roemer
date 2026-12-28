#!/usr/bin/env python3
"""Give Roemer's code and Python package their new names (D141, D142), on any state of the branch.

    python3 tools/rename/rename.py [--check] [--root DIR]
    python3 tools/rename/rename.py --report WEBSITE     where that folder's texts hold an old name; changes nothing

numerical_relativity:: -> roemer_core::, numerical_relativity_gpu:: -> roemer_gpu::, the Python package -> roemer.
Applies edits.patch, moves the Python package, replaces by rules and puts changelog.md under Breaking. It stops and writes nothing if
the checkout has uncommitted changes, if the patch does not fit, or if an old name stands in a place that no rule and no exception
below knows. Such a place needs a line in edits.patch, a rule, or an exception. --check only looks.
"""
import argparse
import re
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
OLD = re.compile(r"numerical[_-]relativity|NUMERICAL_RELATIVITY|pypi-roemer", re.I)

# Files that say what was: never changed.
HISTORY = re.compile(
    r"(REVIEW[^/]*|HANDOVER\.md|context_ai_assisted_development/.*|verification/.*|tools/rename/.*"
    r"|benchmarks/(results|release_records|regression/logs)/.*)$"
)
# (old folder or file, new; None: it goes)
MOVES = [
    ("python/python/roemer/__init__.py", None),
    ("python/python/numerical_relativity/", "python/python/roemer/"),
    ("python/tests/test_numerical_relativity.py", "python/tests/test_roemer.py"),
    ("packaging/pypi-roemer/", None),
]
# (files, what, by what)
RULES = [
    (r".*", r"\bnumerical_relativity_gpu(?=::)", "roemer_gpu"),
    (r".*", r"\bnumerical_relativity(?=::)", "roemer_core"),
    (r"docs/guide/.*\.md", r"`numerical_relativity_gpu`", "`roemer_gpu`"),
    # (the crates' names before 0.16.1, left in comments)
    (r".*\.(rs|cu)", r"-p numerical-relativity(?![\w-])", "-p roemer-core"),
    (r".*\.(rs|cu)", r"\bnumerical-relativity-gpu\b", "roemer-gpu"),
    (r".*\.rs", r"(\buse |\bextern crate )numerical_relativity_gpu(?=;| as )", r"\1roemer_gpu"),
    (r".*\.rs", r"(\buse |\bextern crate )numerical_relativity(?=;| as )", r"\1roemer_core"),
    (r"python/.*\.py", r"\b(import|from) numerical_relativity\b", r"\1 roemer"),
    (r"tools/stable-interface/recorded/rust\.txt", r"\bnumerical_relativity_gpu\b", "roemer_gpu"),
    (r"tools/stable-interface/recorded/rust\.txt", r"\bnumerical_relativity\b", "roemer_core"),
]
# (files, a pattern that covers the old name where it may stay)
STAYS = [
    # the ordinary word, as in "a numerical-relativity code"
    (r".*", r"\bnumerical-relativity\s+(software|codes?|run files|research)\b"),
    (r"(.*/)?(Cargo|pyproject)\.toml", r'^keywords = \[.*"numerical-relativity".*\]'),
    # what a user of the old Python package has to know
    (r"docs/guide/src/python\.md|python/README\.md", r"[Ii]f the package `numerical-relativity` is installed too|pip uninstall numerical-relativity"),
    (r"python/python/roemer/__init__\.py", r"[Tt]he package numerical-relativity|pip uninstall numerical-relativity|version\(\"numerical-relativity\"\)"),
    (r"python/tests/test_interface\.py", r"\"\"\"numerical-relativity up to 0\.16\.1|pip uninstall numerical-relativity|\[\"numerical-relativity\"\]"),
]


def git(root, *a, **k):
    return subprocess.run(["git", "-C", str(root), *a], capture_output=True, text=True, **k)


def moved(path):
    for old, new in MOVES:
        if path == old or old.endswith("/") and path.startswith(old):
            return new and new + path[len(old):]
    return path


def patched(root, files):
    """The files that edits.patch changes, as they are after it: {path: text}, or a list of what does not fit."""
    patch = HERE / "edits.patch"
    names = re.findall(r"^\+\+\+ b/(.*)$", patch.read_text(), re.M)
    if missing := [f"{n}: edits.patch changes it, and it is not there" for n in names if n not in files]:
        return missing
    with tempfile.TemporaryDirectory() as t:
        for n in names:
            (Path(t) / n).parent.mkdir(parents=True, exist_ok=True)
            (Path(t) / n).write_bytes((root / n).read_bytes())
        # (one after the other in a folder that is no repository; every hunk that does not fit is told)
        r = subprocess.run(["git", "apply", "--verbose", str(patch)], cwd=t, capture_output=True, text=True, env={"GIT_CEILING_DIRECTORIES": str(Path(t).parent), "PATH": "/usr/bin:/bin", "LC_ALL": "C"})
        if r.returncode:
            return [x.replace("error: patch failed: ", "").strip() + ": the hand-made edit there does not fit: correct edits.patch" for x in r.stderr.splitlines() if "patch failed" in x] or [r.stderr]
        return {n: (Path(t) / n).read_text() for n in names}


def changelog(text):
    """The rules for what is not yet released, and the new entry at the head of its Breaking part."""
    head, sep, rest = text.partition("## [Unreleased]\n")
    end = re.search(r"^## \[", rest, re.M)
    new, old = rest[: end.start()], rest[end.start():]
    new = replace("CHANGELOG.md", new)
    if not sep or new.count("### Breaking\n") != 1:
        return None, []
    left = [(head + sep + new[: m.start()]).count("\n") + 1 for m in OLD.finditer(new)]
    return head + sep + new.replace("### Breaking\n", "### Breaking\n" + (HERE / "changelog.md").read_text(), 1) + old, left


def replace(path, text):
    for files, what, by in RULES:
        if re.fullmatch(files, path):
            text = re.sub(what, by, text, flags=re.M)
    return text


def left(path, text):
    """The lines with an old name that nothing covers."""
    return [text.count("\n", 0, m.start()) + 1 for m in left_spans(path, text)]


def left_spans(path, text):
    covered = [m.span() for files, what in STAYS if re.fullmatch(files, path) for m in re.finditer(what, text, re.M)]
    return [m for m in OLD.finditer(text) if not any(a <= m.start() and m.end() <= b for a, b in covered)]


def report(site):
    """The places of a website's folder that hold an old name, for changing by hand."""
    if not site.is_dir():
        sys.exit(f"{site}: no such folder")
    tracked = git(site, "ls-files", "-z")
    files = [site / x for x in tracked.stdout.split("\0")[:-1]] if tracked.returncode == 0 else sorted(site.rglob("*"))
    lines, guide = 0, 0
    for p in files:
        if p.is_symlink() or not p.is_file():
            continue
        try:
            text = p.read_text()
        except UnicodeDecodeError:
            continue
        name = p.relative_to(site).as_posix()
        for m in left_spans(name, text):
            if name.startswith("docs/"):
                guide += 1
                continue
            lines += 1
            start = text.rfind("\n", 0, m.start()) + 1
            print(f"{name}:{text.count(chr(10), 0, m.start()) + 1}: …{text[max(start, m.start() - 60):m.end() + 60].splitlines()[0]}…")
    print(f"{lines} places; {guide} more in docs/, which is built from the guide")


def main():
    a = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    a.add_argument("--check", action="store_true", help="only look, write nothing")
    a.add_argument("--root", type=Path, default=HERE.parents[1])
    a.add_argument("--report", type=Path, metavar="WEBSITE", help="only list the places of a website's folder that hold an old name")
    o = a.parse_args()
    if o.report:
        return report(o.report.resolve())
    root = o.root.resolve()
    if dirty := [x for x in git(root, "status", "--porcelain").stdout.splitlines() if "tools/rename/" not in x]:
        sys.exit("uncommitted changes: commit them first\n" + "\n".join(dirty[:10]))
    files = git(root, "ls-files", "-z").stdout.split("\0")[:-1]
    if "python/python/numerical_relativity/__init__.py" not in files:
        sys.exit("nothing to do: this checkout has the new names")

    stop, out, history = [], {}, {}
    edits = patched(root, set(files))
    if isinstance(edits, list):
        sys.exit("Stopped, nothing is written:\n" + "\n".join(edits))
    for path in files:
        p = root / path
        if HISTORY.fullmatch(path):
            if p.is_file() and not p.is_symlink() and (n := len(OLD.findall(p.read_bytes().decode("utf-8", "replace")))):
                history[path] = n
            continue
        to = moved(path)
        if OLD.search(to or ""):
            stop.append(f"{path}: the name of the file")
        if to is None or p.is_symlink() or not p.is_file():
            continue
        if to != path and to in files and moved(to) is not None:
            stop.append(f"{path} -> {to}: that file exists")
        raw = p.read_bytes()
        try:
            text = raw.decode("utf-8")
        except UnicodeDecodeError:
            if OLD.search(raw.decode("latin-1")):
                stop.append(f"{path}: not text, and it holds an old name")
            continue
        text = edits.get(path, text)
        if path == "CHANGELOG.md":
            text, lines = changelog(text)
            if text is None:
                stop.append(f"{path}: no single '### Breaking' under '## [Unreleased]'")
                continue
        else:
            was = text
            text = replace(path, text)
            lines = left(to, text)
            if path.startswith("tools/stable-interface/recorded/") and was.splitlines() == sorted(was.splitlines()):
                text = "".join(x + "\n" for x in sorted(text.splitlines()))
        shown = text.split("\n")
        stop += [f"{path}:{n}: {shown[n - 1].strip()[:160]}" for n in sorted(set(lines))]
        if text.encode() != raw:
            out[path] = text
    if stop:
        sys.exit("Stopped, nothing is written. No rule and no exception of tools/rename/rename.py knows:\n" + "\n".join(stop))
    print(f"{len(out)} files change; {sum(history.values())} old names stay in {len(history)} files of history")
    if o.check:
        return
    for path, text in out.items():
        (root / path).write_bytes(text.encode())
    for path in files:
        to = moved(path)
        if to is None and not HISTORY.fullmatch(path):
            git(root, "rm", "-qf", path, check=True)
    for path in files:
        to = moved(path)
        if to not in (None, path) and not HISTORY.fullmatch(path):
            (root / to).parent.mkdir(parents=True, exist_ok=True)
            git(root, "mv", path, to, check=True)
    for old, _ in MOVES:  # (git leaves a folder whose last file it moved)
        if old.endswith("/") and (root / old).is_dir() and not any((root / old).iterdir()):
            (root / old).rmdir()
    git(root, "add", "-u", check=True)
    print("done, staged and not committed. Now: the checks of rebuild_names.md, then `git rm -r tools/rename` and commit")


if __name__ == "__main__":
    main()
