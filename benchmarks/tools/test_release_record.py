"""Tests of release_record.py: `python -m pytest benchmarks/tools/test_release_record.py`."""
import json
import re

import release_record as rr

LOG = rr.ROOT / "benchmarks/regression/logs/release_0.12.0.log"


def test_the_integration_log_of_0_12_0():
    r = rr.read_logs([LOG.read_text()], {})
    assert (r["passed"], r["failed"], r["ignored"], r["wall_time_s"], r["verdict"]) == (1, 0, 0, 3756.36, "passed")
    assert (r["card"], r["driver"]) == ("NVIDIA GeForce RTX 4090", "580.196.07")
    assert r["commit"] == "62452c17ad48df4059d0d84da9be3d1c7a4dae41"
    assert [c["name"] for c in r["cases"]] == ["r1", "star", "headon"]
    assert len(r["quantities"]) == 17
    assert r["quantities"][0] == {"case": "r1", "name": "chi", "reference": 0.6874133340811318, "value": 0.6874133342242379,
                                  "tolerance": 1e-5, "tolerance_kind": "relative", "verdict": "passed"}


def test_rows_of_the_table():
    marks = {("sigw", "peak_vs"): {"tolerance": 0.075, "paper": "a paper"}}
    row = lambda s: rr.quantity(rr.ROW.match(s), marks)
    q = row("sigw.peak_vs    2.316    2.209    -4.62e-2    7e-2 rel ok")
    assert (q["tolerance"], q["paper"], q["verdict"]) == (0.075, "a paper", "passed")
    q = row("sgb.phi     to be recorded     0.1298     -     1e-6 rel NEW")
    assert (q["reference"], q["value"], q["verdict"]) == (None, 0.1298, "no reference")
    assert row("sgb.phi     ~0.1298     0.1298     0.00e0     1e-6 rel NEW")["reference"] is None
    q = row("r1.chi     0.68     ERROR: no series horizon_3     -     1e-5 rel FAIL")
    assert (q["value"], q["error"], q["verdict"]) == (None, "no series horizon_3", "failed")


def test_suites_that_did_not_pass():
    ok = "running 2 tests\ntest result: ok. 1 passed; 0 failed; 1 ignored; 0 measured; 0 filtered out; finished in 1.50s\n"
    r = rr.read_logs([ok + ok, ok], {})
    assert (r["passed"], r["ignored"], r["wall_time_s"], r["verdict"]) == (3, 3, 4.5, "passed")
    failed = ok.replace("ok. 1 passed; 0 failed", "FAILED. 0 passed; 1 failed")
    assert rr.read_logs([ok + failed], {})["verdict"] == "failed"
    crashed = rr.read_logs([ok + "running 5 tests\n"], {})
    assert crashed["verdict"] == "failed" and "without a result" in crashed["problems"][0]
    assert rr.read_logs([ok + "# exit status 101\n"], {})["verdict"] == "failed"


def test_pytest_output():
    r = rr.read_logs(["======== 16 passed, 1 skipped in 12.34s ========\n"], {})
    assert (r["passed"], r["ignored"], r["wall_time_s"], r["verdict"]) == (16, 1, 12.34, "passed")
    assert rr.read_logs(["17 passed in 3.00s\n"], {})["passed"] == 17


def test_a_record_holds_the_release_date_only(tmp_path, monkeypatch):
    monkeypatch.setattr(rr, "RECORDS", tmp_path)
    argv = ["x", "add", "0.12.0", "--name", "Release integration test", "--command", "benchmarks/regression/run.sh", "--log", str(LOG)]
    monkeypatch.setattr("sys.argv", argv)
    rr.main()
    rr.main()  # replaced, not doubled
    monkeypatch.setattr("sys.argv", ["x", "released", "0.12.0", "2026-12-21"])
    rr.main()
    text = (tmp_path / "0.12.0.json").read_text()
    rec = json.loads(text)
    assert len(rec["suites"]) == 1 and rec["released"] == "2026-12-21"
    assert re.findall(r"20\d\d-?\d\d-?\d\d", text) == ["2026-12-21"]
    assert "missing: GPU suite on the card" in rr.problems(rec)


def test_a_partial_record_says_what_is_not_recorded(tmp_path, monkeypatch):
    monkeypatch.setattr(rr, "RECORDS", tmp_path)

    def run(*argv):
        monkeypatch.setattr("sys.argv", ["x", *argv])
        rr.main()
        return json.loads((tmp_path / "0.12.0.json").read_text())

    run("not-recorded", "0.12.0", "--name", "Python packages", "--why", "The log was not kept.")
    rec = run("not-recorded", "0.12.0", "--name", "Release integration test", "--why", "Not found.")
    assert [n["name"] for n in rec["not_recorded"]] == ["Release integration test", "Python packages"]
    found = rr.problems(rec)
    assert "not recorded: Python packages (The log was not kept.)" in found and "missing: Processor suite" in found
    assert "missing: Python packages" not in found
    add = ("add", "0.12.0", "--name", "Release integration test", "--command", "run.sh", "--log", str(LOG), "--note", "A note.")
    rec = run(*add)
    assert [n["name"] for n in rec["not_recorded"]] == ["Python packages"]
    assert rec["suites"][0]["note"] == "A note."
