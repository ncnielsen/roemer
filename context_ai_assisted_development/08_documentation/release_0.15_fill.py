#!/usr/bin/env python3
"""Release 0.15.0: put the numbers of the test record into the texts. Used by release_0.15_checklist.md.

  release_0.15_fill.py texts --day 26 --hip 7.1.52801-9999 --two-computers "..."
        CHANGELOG.md, CITATION.cff and the guide of this repository. Only after the Author has allowed the three new references
        of the integration test: the changelog then says that they are recorded, and why
  release_0.15_fill.py site DRAFT WEBSITE --day 26 --two-computers "..." [--notes FILE]
        the edits and the news of the website draft (site_015.md) into WEBSITE; the release notes into FILE

Every number comes from benchmarks/release_records/0.15.0.json. Nothing is written if a suite is missing or has failed, if a
place is not found exactly once, or if a mark is left over.
"""
import argparse
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def record():
    p = ROOT / "benchmarks/release_records/0.15.0.json"
    if not p.exists():
        sys.exit(f"{p} is missing")
    s = {x["name"]: x for x in json.loads(p.read_text())["suites"]}
    for k in ("GPU suite on the card", "Golden runs on the card", "Run files on both devices", "Options on the card", "Release integration test",
              "GPU suite on an AMD card"):
        if k not in s or s[k]["verdict"] != "passed":
            sys.exit(f"the record has no passed suite \"{k}\"")
    if [x["test"] for x in s["GPU suite on the card"].get("repeated", [])] != ["multi::star::tests::cost::cost_of_matter"]:
        sys.exit("the texts say that one measurement of speed, cost_of_matter, passed in its repeat; the record says something else")
    return s


def cards(s):
    """What ran on the RTX 4090, in words."""
    n = lambda k: s[k]["passed"]
    q = s["Release integration test"]["quantities"]
    return (f"the GPU suite with its ignored tests ({n('GPU suite on the card')} passed, one of them, a measurement of speed, in its repeat on a quiet computer), the regression tests ({n('Golden runs on the card')}), whole run files on both devices "
            f"({n('Run files on both devices')}), the card tests of the algebraic constraints, the floor of χ and the dissipation weight ({n('Options on the card')}) and the release integration test ({len(q)} quantities within tolerance)")


def once(t, old, new, where):
    if t.count(old) != 1:
        sys.exit(f"{where}: found {t.count(old)} times, not once: {old[:90]}")
    return t.replace(old, new)


def texts(a):
    s = record()
    q = {(x["case"], x["name"]): x for x in s["Release integration test"]["quantities"]}
    e, j, h = (q[k]["reference"] for k in (("r1", "E_rad"), ("r1", "J_z_rad"), ("headon", "E_rad_r10")))
    if abs(e / 0.034142124654481264 - 1) < 1e-4 or abs(h / 0.00015941247821533528 - 1) < 1e-4:
        sys.exit("the record compares with the references of 0.14: record the new ones and run the integration test again first")
    for got, first in ((e, 0.033572), (j, 0.24139), (h, 1.1330e-4)):
        if abs(got / first - 1) > 1e-3:
            sys.exit(f"the recorded {got} is not the value of 24 December ({first}): the changelog's explanation must be written anew")
    commit, amd, amd_commit = s["GPU suite on the card"]["commit"][:8], s["GPU suite on an AMD card"]["passed"], s["GPU suite on an AMD card"]["commit"][:8]
    log = "benchmarks/regression/logs/release_0.15.0.log"
    if not (ROOT / log).exists():
        sys.exit(f"{log} is missing")
    out = {}
    t = (ROOT / "CHANGELOG.md").read_text()
    t = once(t, "## [0.15.0] — 2026-12-XX", f"## [0.15.0] — 2026-12-{a.day}", "CHANGELOG.md")
    t = once(t, "integration test:* TO FILL. Predicted before any run: `r1` E_rad 0.034142 → 0.034341, J_z_rad 0.24593 → 0.24590; `headon` E_rad_r10 1.5941e-4 → 1.0790e-4.",
             f"integration test* (old → new; in brackets the value predicted before any run): `r1` E_rad 0.034142 → {e:#.5g} (0.034341), J_z_rad 0.24593 → {j:#.5g} (0.24590);\n"
             f"    `headon` E_rad_r10 1.5941e-4 → {h:.4e} (1.0790e-4). **All three lie outside their predictions** (0.2, 0.2 and 3 % allowed). The predictions took the metric on the spheres from the formula\n"
             f"    for one hole at rest in isotropic coordinates; around moving holes its angular part is smaller. The spacetime is unchanged. `headon`: the check fixed before the run missed (2.45 % away, 1 % allowed; its\n"
             f"    formula held only for a metric that stands still); a blind check with another collision, its prediction committed before the run, confirmed the cause (0.83 %, 1 % allowed).\n"
             f"    `r1`: the old record with the measured metric gives both new values within 0.2 %; this was not blind. The new values of `r1` still carry an error of about 1 % from the areal radius (above).\n"
             f"    Calculations: `benchmarks/regression/headon_energy` and `r1_energy`.".replace("e-04", "e-4"), "CHANGELOG.md")
    t = re.sub(r"TO FILL \(RTX 4090: GPU suite with the ignored tests.*?0\.15\.0\.json`\)\.", lambda _: (
        f"on an RTX 4090, at git {commit}: {cards(s)}; log\n  `{log}`. On an RX 9070 XT, at git {amd_commit}: {amd} GPU tests, all passed. On both computers in one run: {a.two_computers}. The whole record: `benchmarks/release_records/0.15.0.json`."), t)
    out["CHANGELOG.md"] = t
    out["CITATION.cff"] = once((ROOT / "CITATION.cff").read_text(), 'date-released: "2026-12-XX"', f'date-released: "2026-12-{a.day}"', "CITATION.cff")
    v = (ROOT / "docs/guide/src/validation.md").read_text()
    v = once(v, "HIP TO FILL, December 2026): TO FILL of TO FILL GPU tests passed.", f"HIP {a.hip}, December 2026): all {amd} GPU tests passed.", "validation.md")
    out["docs/guide/src/validation.md"] = once(v, "compare every value with the processor's; TO FILL differ.", "compare every value with the processor's; 0 differ.", "validation.md")
    for f, t in out.items():
        if re.search(r"TO FILL|20\d\d-\d\d-XX", t):
            sys.exit(f"{f}: a mark is left: {re.search(r'.{0,60}(TO FILL|20..-..-XX).{0,40}', t)[0]}")
    for f, t in out.items():
        (ROOT / f).write_text(t)
        print("written:", f)


def site(a):
    s = record()
    amd = str(s["GPU suite on an AMD card"]["passed"])
    t = Path(a.draft).read_text()
    short = f"{s['GPU suite on the card']['passed']} GPU tests (one of them in its repeat), {s['Golden runs on the card']['passed']} regression tests, {s['Run files on both devices']['passed']} run files and the release integration test"
    for n, v in {1: short, 2: f"all {amd} GPU tests", 3: a.two_computers, 4: a.day, 5: amd, 6: amd, 7: "0"}.items():
        t = t.replace(f"TO FILL-{n}", v)
    notes = re.search(r"^## Release notes\n\n\*\*(.*?)\*\*\n\n(.*?)\n## News", t, re.S | re.M)
    edits = re.findall(r"### Edit (\d+): `([^`]+)`\n(?:\n\*.*?\*\n)?\nOld:\n```\n(.*?)\n```\nNew:\n```\n(.*?)\n```\n", t + "\n", re.S)
    if not notes or len(edits) != t.count("### Edit"):
        sys.exit(f"the draft cannot be read: {len(edits)} of {t.count('### Edit')} edits")
    www, files = Path(a.website), {}
    for n, f, old, new in edits:
        now = files.get(f) or (www / f).read_text()
        files[f] = once(now, old, "" if new == "(nothing)" else new, f"Edit {n}, {f}")
    news = json.loads(files.get("data/news.json") or (www / "data/news.json").read_text())
    news += json.loads(re.search(r"^## News.*?```json\n(.*?)\n```", t, re.S | re.M)[1])
    files["data/news.json"] = json.dumps(news, indent=1, ensure_ascii=False) + "\n"
    # the two cards' own lines and the count of regression tests ("golden runs" in the record)
    now, golden = lambda f: files.get(f) or (www / f).read_text(), s["Golden runs on the card"]
    m, day = now("data/measurements.json"), f'"date": "{a.day} Dec 2026"'
    m = once(m, '"code": "0.14.0",\n    "tests": "156",\n    "date": "23 Dec 2026"', f'"code": "0.15.0",\n    "tests": "{amd}",\n    {day}', "measurements.json")
    files["data/measurements.json"] = once(m, '"code": "0.14.0",\n    "tests": "127",\n    "date": "23 Dec 2026",\n    "current": true,\n    "golden": "22"',
        f'"code": "0.15.0",\n    "tests": "{s["GPU suite on the card"]["passed"]}",\n    {day},\n    "current": true,\n    "golden": "{golden["passed"]}"', "measurements.json")
    f = "verification/computational-equivalence.html"
    files[f] = once(now(f), "Release 0.14 passed 22 of 22 regression tests", f"Release 0.15 passed {golden['passed']} of {golden['passed'] + golden['failed']} regression tests", f)
    for f, x in files.items():
        if "TO FILL" in x or "RELEASE-FILL" in x:
            sys.exit(f"{f}: a mark is left: {re.search(r'.{0,60}(TO FILL|RELEASE-FILL).{0,40}', x)[0]}")
        if f.endswith(".json"):
            json.loads(x)
    for f, x in files.items():
        (www / f).write_text(x)
    print(f"{len(edits)} edits in {len(files)} files, and the news")
    if a.notes:
        Path(a.notes).write_text(notes[2].strip() + "\n")
        print("release notes:", a.notes, "\ntitle:", notes[1])


p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
c = p.add_subparsers(dest="what", required=True)
x = c.add_parser("texts")
x.add_argument("--hip", required=True)
y = c.add_parser("site")
y.add_argument("draft")
y.add_argument("website")
y.add_argument("--notes")
for z in (x, y):
    z.add_argument("--day", required=True)
    z.add_argument("--two-computers", required=True)
a = p.parse_args()
if not re.fullmatch(r"\d\d", a.day) or any("FILL" in v or not v for v in vars(a).values() if isinstance(v, str)):
    sys.exit("an argument is empty or not filled in (--day: two digits)")
texts(a) if a.what == "texts" else site(a)
