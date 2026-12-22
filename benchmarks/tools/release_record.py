#!/usr/bin/env python3
"""The test record of a release (decision D54): benchmarks/release_records/<version>.json, built from the suites' logs.

  release_record.py add VERSION --name NAME --command COMMAND --log LOG [LOG ...] [--processor P --threads N] [--card C]
  release_record.py not-recorded VERSION --name NAME --why WHY
  release_record.py released VERSION YYYY-MM-DD
  release_record.py show VERSION
  release_record.py check VERSION

`add` reads one suite's log (the output of `cargo test`, of pytest, or a log of benchmarks/regression/run.sh) and puts
the suite into the record; a suite of the same name is replaced. Several logs count as one suite. `not-recorded` says
that no log of a suite was kept, and why; the record then stays partial. `check` fails unless
every suite a release needs is there and passed, and the release date is set. The format is described in
benchmarks/release_records/README.md. Only the release has a date: the logs' own dates are not read.
"""
import argparse
import datetime
import json
import re
import sys
import tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RECORDS = ROOT / "benchmarks/release_records"
REFERENCE = ROOT / "benchmarks/regression/reference.toml"
FORMAT = 1
# the suites every release has, by name, in the order of the record
SUITES = [
    "Processor suite",
    "GPU suite, emulated",
    "GPU suite on the card",
    "Golden runs on the card",
    "Release integration test",
    "Python packages",
]

RESULT = re.compile(r"^test result: (?:ok|FAILED)\. (\d+) passed; (\d+) failed; (\d+) ignored; .*finished in ([\d.]+)s")
RUNNING = re.compile(r"^running \d+ tests?$")
PYTEST = re.compile(r"^=* ?((?:\d+ \w+(?:, )?)+) in ([\d.]+)s\b")
CASE = re.compile(r"^== (\w+): .*; ([\d.]+) s\)$")
ROW = re.compile(r"^([\w-]+)\.(\S+)\s+(to be recorded|~?\S+)\s+(ERROR: .*?|\S+)\s+(\S+)\s+(\S+) (rel|abs) (ok|NEW|FAIL)$")
VERDICT = {"ok": "passed", "FAIL": "failed", "NEW": "no reference"}


def quantity(m, marks):
    """One row of the integration test's table; `marks`: the quantities of reference.toml by (case, name)."""
    case, name, ref, value, _, tol, kind, ok = m.groups()
    q = {"case": case, "name": name, "reference": None, "value": None, "tolerance": float(tol),
         "tolerance_kind": {"rel": "relative", "abs": "absolute"}[kind], "verdict": VERDICT[ok]}
    if ref != "to be recorded" and not ref.startswith("~"):
        q["reference"] = float(ref)
    if value.startswith("ERROR: "):
        q["error"] = value.removeprefix("ERROR: ")
    else:
        q["value"] = float(value)
    # the table rounds the tolerance to one digit; the reference file has it exactly, and the paper compared with
    mark = marks.get((case, name))
    if mark and float(f"{mark['tolerance']:.0e}") == q["tolerance"]:
        q["tolerance"] = mark["tolerance"]
        if "paper" in mark:
            q["paper"] = mark["paper"]
    return q


def read_logs(texts, marks):
    """Counts, time, card, commit and the integration test's quantities from a suite's logs."""
    s = {"passed": 0, "failed": 0, "ignored": 0, "wall_time_s": 0.0}
    started = finished = 0
    cases, quantities, commits, bad = [], [], [], []
    for text in texts:
        for line in text.splitlines():
            line = line.rstrip()
            if m := RESULT.match(line):
                for k, v in zip(("passed", "failed", "ignored"), m.groups()):
                    s[k] += int(v)
                s["wall_time_s"] += float(m[4])
                finished += 1
            elif RUNNING.match(line):
                started += 1
            elif m := PYTEST.match(line):
                n = {w: int(k) for k, w in re.findall(r"(\d+) (\w+)", m[1])}
                s["passed"] += n.get("passed", 0)
                s["failed"] += n.get("failed", 0) + n.get("error", 0) + n.get("errors", 0)
                s["ignored"] += n.get("skipped", 0) + n.get("deselected", 0)
                s["wall_time_s"] += float(m[2])
                started, finished = started + 1, finished + 1
            elif m := re.match(r"# GPU: (.+), (\S+)$", line):
                s["card"], s["driver"] = m.groups()
            elif m := re.match(r"# git ([0-9a-f]{7,40})(.*)$", line):
                commits.append(m[1])
                if m[2]:
                    bad.append(f"the tested tree was not the commit{m[2]}")
            elif m := re.match(r"# exit status (\d+)$", line):
                if m[1] != "0":
                    bad.append(f"exit status {m[1]}")
            elif re.match(r"error: (test failed|could not compile|\d+ targets? failed)", line):
                bad.append(line)
            elif m := CASE.match(line):
                cases.append({"name": m[1], "wall_time_s": float(m[2])})
            elif m := ROW.match(line):
                quantities.append(quantity(m, marks))
    if finished == 0:
        raise SystemExit("no test results in the log(s)")
    if started != finished:
        bad.append(f"{started - finished} test program(s) started without a result (crashed, or the log is cut)")
    s["wall_time_s"] = round(s["wall_time_s"], 2)
    passed = not bad and s["failed"] == 0 and s["passed"] > 0 and all(q["verdict"] == "passed" for q in quantities)
    s["verdict"] = "passed" if passed else "failed"
    if bad:
        s["problems"] = bad
    if len(set(commits)) == 1:
        s["commit"] = commits[0]
    if cases:
        s["cases"] = cases
    if quantities:
        s["quantities"] = quantities
    return s


def path(version):
    if not re.fullmatch(r"\d+\.\d+\.\d+", version):
        raise SystemExit(f"{version}: a version is X.Y.Z")
    return RECORDS / f"{version}.json"


def load(version):
    p = path(version)
    return json.loads(p.read_text()) if p.exists() else {"format": FORMAT, "version": version, "released": None, "suites": []}


def save(rec):
    order = {n: i for i, n in enumerate(SUITES)}
    for part in (rec["suites"], rec.get("not_recorded", [])):
        part.sort(key=lambda s: order.get(s["name"], len(SUITES)))
    p = path(rec["version"])
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(rec, indent=1, ensure_ascii=False) + "\n")
    print(f"written: {p}")


def marks_of(reference):
    if not reference.exists():
        return {}
    cases = tomllib.loads(reference.read_text()).get("case", [])
    return {(c["name"], q["name"]): q for c in cases for q in c.get("quantity", [])}


def add(a):
    r = read_logs([Path(p).read_text(errors="replace") for p in a.log], marks_of(a.reference))
    hardware = {}
    if a.processor:
        hardware["processor"] = a.processor
    if a.threads:
        hardware["threads"] = a.threads
    card, driver = r.pop("card", None), r.pop("driver", None)
    if a.card or card:
        hardware["card"] = a.card or card
    if driver:
        hardware["driver"] = driver
    if not hardware:
        raise SystemExit("say what the suite ran on: --processor and --threads, or --card")
    commit = a.commit or r.pop("commit", None)
    r.pop("commit", None)
    suite = {"name": a.name, "command": a.command, "commit": commit, "hardware": hardware, **r}
    if a.note:
        suite["note"] = a.note
    rec = load(a.version)
    forget(rec, a.name)
    rec["suites"] = [s for s in rec["suites"] if s["name"] != a.name] + [suite]
    save(rec)
    line(suite)


def forget(rec, name):
    """The suite is no longer listed as not recorded."""
    left = [n for n in rec.pop("not_recorded", []) if n["name"] != name]
    if left:
        rec["not_recorded"] = left


def not_recorded(a):
    rec = load(a.version)
    if any(s["name"] == a.name for s in rec["suites"]):
        raise SystemExit(f"{a.version}: {a.name} is recorded")
    forget(rec, a.name)
    rec.setdefault("not_recorded", []).append({"name": a.name, "why": a.why})
    save(rec)


def released(a):
    datetime.date.fromisoformat(a.date)
    rec = load(a.version)
    rec["released"] = a.date
    save(rec)


def line(s):
    hw = s["hardware"]
    on = ", ".join(str(x) for x in (hw.get("card"), hw.get("processor"), f"{hw['threads']} threads" if "threads" in hw else None) if x)
    print(f"{s['name']:<28} {s['verdict']:<7} {s['passed']:>5} passed {s['failed']:>3} failed {s['ignored']:>4} ignored {s['wall_time_s']:>9.0f} s  {on}")
    for p in [*s.get("problems", []), *([s["note"]] if "note" in s else [])]:
        print(f"    {p}")


def show(a):
    rec = load(a.version)
    print(f"{rec['version']}, released {rec['released'] or '(no date yet)'}")
    for s in rec["suites"]:
        line(s)
        for q in s.get("quantities", []):
            print(f"    {q['case'] + '.' + q['name']:<34} {q['reference']!s:>24} {q['value']!s:>24} {q['tolerance']:g} {q['tolerance_kind']} {q['verdict']}")
    for n in rec.get("not_recorded", []):
        print(f"{n['name']:<28} not recorded: {n['why']}")


def problems(rec):
    why = {n["name"]: n["why"] for n in rec.get("not_recorded", [])}
    out = [] if rec["released"] else ["no release date (release_record.py released)"]
    have = {s["name"]: s for s in rec["suites"]}
    out += [f"missing: {n}" for n in SUITES if n not in have and n not in why]
    out += [f"not recorded: {n} ({w})" for n, w in why.items()]
    out += [f"not passed: {n}" for n, s in have.items() if s["verdict"] != "passed"]
    out += [f"no commit: {n}" for n, s in have.items() if not s["commit"]]
    return out


def check(a):
    found = problems(load(a.version))
    print("\n".join(found) or f"{a.version}: the record is complete and every suite passed")
    sys.exit(bool(found))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(required=True)
    p = sub.add_parser("add", help="put a suite's log into the record")
    p.add_argument("version")
    p.add_argument("--name", required=True, help="; ".join(SUITES) + "; or another")
    p.add_argument("--command", required=True, help="the command that ran it")
    p.add_argument("--log", required=True, nargs="+")
    p.add_argument("--processor")
    p.add_argument("--threads", type=int)
    p.add_argument("--card", help="default: the log's `# GPU:` line")
    p.add_argument("--commit", help="the tested commit; default: the log's `# git` line")
    p.add_argument("--reference", type=Path, default=REFERENCE, help="the integration test's reference file at the tested commit")
    p.add_argument("--note", help="what a reader of the record must know about this suite, one sentence")
    p.set_defaults(run=add)
    p = sub.add_parser("not-recorded", help="say that no log of a suite was kept")
    p.add_argument("version")
    p.add_argument("--name", required=True)
    p.add_argument("--why", required=True, help="one sentence")
    p.set_defaults(run=not_recorded)
    p = sub.add_parser("released", help="set the release date")
    p.add_argument("version")
    p.add_argument("date")
    p.set_defaults(run=released)
    for name, f in (("show", show), ("check", check)):
        p = sub.add_parser(name)
        p.add_argument("version")
        p.set_defaults(run=f)
    a = ap.parse_args()
    a.run(a)


if __name__ == "__main__":
    main()
