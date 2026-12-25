"""Tests of release_record.py: `python -m pytest benchmarks/tools/test_release_record.py`."""
import json
import re

import pytest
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


def program(lines, announced, end=None, target="unittests src/lib.rs"):
    """A made-up log: (test, result) lines, "" for a test that was cut off, and the last line."""
    out = [f"     Running {target} (target/release/deps/some_crate-0a1b2c3d)", "", f"running {announced} tests" if announced != 1 else "running 1 test"]
    out += [f"test {n} ... {r}" for n, r in lines]
    if end:
        p, f = end
        out += ["", f"test result: {'FAILED' if f else 'ok'}. {p} passed; {f} failed; 0 ignored; 0 measured; 0 filtered out; finished in 2.00s"]
    return "\n".join(out) + "\n"


FIRST = program([("a", "ok"), ("b", "FAILED")], 2, (1, 1)) + "error: test failed, to rerun pass `--lib`\n"
PRINTS = "running 1 test\ntest b ... speed 3\nmore numbers\n{0}\n\ntest result: {0}. {1} passed; {2} failed; 0 ignored; 0 measured; 1 filtered out; finished in 7.00s\n"


def test_a_named_repeat_counts_and_is_told():
    assert rr.read_logs([FIRST], {})["verdict"] == "failed"
    r = rr.read_logs([FIRST], {}, [("b", PRINTS.format("ok", 1, 0), "The processor was busy.")])
    assert (r["passed"], r["failed"], r["verdict"], r["wall_time_s"]) == (2, 0, "passed", 2.0)
    assert r["repeated"] == [{"test": "b", "first": "failed", "repeat": "passed", "wall_time_s": 7.0, "why": "The processor was busy."}]
    assert rr.told(r) == ["b failed at first and passed when repeated: The processor was busy."]
    # one log may hold the repeats of several tests, and one reason is told once
    many = program([("b", "FAILED"), ("c", "FAILED")], 2, (0, 2)) + "error: test failed, to rerun pass `--lib`\n"
    log = program([("a", "ok"), ("b", "ok"), ("c", "ok")], 3, (3, 0))
    r = rr.read_logs([many], {}, [("b", log, "busy"), ("c", log, "busy")])
    assert (r["passed"], r["failed"], r["verdict"], rr.told(r)) == (2, 0, "passed", ["b, c failed at first and passed when repeated: busy."])
    # the failed test alone in its log, with its numbers between name and result
    r = rr.read_logs([program([("a", "ok")], 1, (1, 0)), PRINTS.format("FAILED", 0, 1)], {}, [("b", PRINTS.format("ok", 1, 0), "busy")])
    assert (r["passed"], r["verdict"]) == (2, "passed")


def test_a_repeat_hides_nothing():
    good = PRINTS.format("ok", 1, 0)
    r = rr.read_logs([FIRST], {}, [("b", PRINTS.format("FAILED", 0, 1), "busy")])
    assert (r["failed"], r["verdict"], r["repeated"][0]["repeat"]) == (1, "failed", "failed")
    # another failure beside it, a crash beside it, a log that says the tree was changed
    two = program([("b", "FAILED"), ("c", "FAILED")], 2, (0, 2))
    r = rr.read_logs([two], {}, [("b", good, "busy")])
    assert (r["passed"], r["failed"], r["verdict"]) == (1, 1, "failed")
    assert rr.read_logs([FIRST, "running 3 tests\n"], {}, [("b", good, "busy")])["verdict"] == "failed"
    assert rr.read_logs([FIRST + "error: could not compile `x`\n"], {}, [("b", good, "busy")])["verdict"] == "failed"
    assert rr.read_logs([FIRST], {}, [("b", good + "running 1 test\n", "busy")])["verdict"] == "failed"
    for repeats in ([("a", good, "busy")],                                   # it passed at first
                    [("c", good, "busy")],                                   # it is not in the repeat's log
                    [("b", good, " ")],                                      # no reason
                    [("b", good, "busy"), ("b", good, "busy")]):             # two repeats
        with pytest.raises(SystemExit):
            rr.read_logs([FIRST], {}, repeats)
    with pytest.raises(SystemExit):                                          # it failed twice
        rr.read_logs([FIRST, FIRST], {}, [("b", good, "busy")])


def test_a_repeat_of_a_name_that_two_programs_have():
    first = program([("b", "ok")], 1, (1, 0), "tests/x.rs") + program([("b", "FAILED")], 1, (0, 1), "tests/y.rs")
    again = program([("b", "ok")], 1, (1, 0), "tests/y.rs")
    r = rr.read_logs([first], {}, [("b in tests/y.rs", again, "busy")])
    assert (r["passed"], r["failed"], r["verdict"], r["repeated"][0]["test"]) == (2, 0, "passed", "b in tests/y.rs")
    assert rr.told(r) == ["b in tests/y.rs failed at first and passed when repeated: busy."]
    for name, log in (("b", again), ("b in tests/x.rs", again), ("b in tests/y.rs", program([("b", "ok")], 1, (1, 0), "tests/x.rs"))):
        with pytest.raises(SystemExit):
            rr.read_logs([first], {}, [(name, log, "busy")])


def test_a_stopped_part_is_counted_from_its_lines():
    part = program([("a", "ok"), ("b", "ok"), ("c", "")], 5)
    rest = program([("c", "ok"), ("d", "ok"), ("e", "ok")], 3, (3, 0))
    assert rr.read_logs([part, rest], {})["verdict"] == "failed"            # not named as stopped
    r = rr.read_logs([rest], {}, stopped=[(part, "It was too slow.")])
    assert (r["passed"], r["failed"], r["verdict"]) == (5, 0, "passed")
    assert r["stopped"] == [{"passed": 2, "failed": 0, "ignored": 0, "without_result": ["c"], "why": "It was too slow."}]
    assert "It was too slow" in rr.told(r)[0] and "Without a result there: c." in rr.told(r)[0]
    # a test that passed in two parts counts once
    again = program([("b", "ok"), ("c", "ok"), ("d", "")], 4)
    r = rr.read_logs([program([("d", "ok"), ("e", "ok")], 2, (2, 0))], {}, stopped=[(part, "slow"), (again, "slow")])
    assert (r["passed"], [p["passed"] for p in r["stopped"]], r["verdict"]) == (5, [2, 1], "passed")


def test_a_stopped_part_hides_nothing():
    part = program([("a", "ok"), ("b", "FAILED"), ("c", "")], 5)
    rest = program([("c", "ok"), ("d", "ok"), ("e", "ok")], 3, (3, 0))
    assert rr.read_logs([rest], {}, stopped=[(part, "slow")])["failed"] == 1
    assert rr.read_logs([rest, program([("b", "ok")], 1, (1, 0))], {}, stopped=[(part, "slow")])["verdict"] == "failed"      # passed later, but not named
    r = rr.read_logs([rest], {}, [("b", PRINTS.format("ok", 1, 0), "busy")], [(part, "slow")])
    assert (r["passed"], r["verdict"]) == (5, "passed")
    clean = program([("a", "ok"), ("b", "ok"), ("c", "")], 5)
    r = rr.read_logs([program([("d", "ok"), ("e", "ok")], 2, (2, 0))], {}, stopped=[(clean, "slow")])
    assert r["verdict"] == "failed" and r["problems"] == ["no result anywhere: c"]
    r = rr.read_logs([program([("c", "ok"), ("d", "ok")], 2, (2, 0))], {}, stopped=[(clean, "slow")])
    assert r["verdict"] == "failed" and "1 of them are in no log" in r["problems"][0]
    # a test of the same name in another program is another test
    r = rr.read_logs([program([("c", "ok"), ("d", "ok"), ("e", "ok")], 3, (3, 0), "src/main.rs")], {}, stopped=[(clean, "slow")])
    assert r["verdict"] == "failed"
    for wrong in ((rest, "slow"), (clean, ""), (rest + clean, "slow")):     # ended, no reason, an ended program in front
        with pytest.raises(SystemExit):
            rr.read_logs([rest], {}, stopped=[wrong])


def test_the_note_tells_of_repeats_and_stopped_parts(tmp_path, monkeypatch):
    monkeypatch.setattr(rr, "RECORDS", tmp_path)
    for name, text in (("first", FIRST), ("again", PRINTS.format("ok", 1, 0))):
        (tmp_path / name).write_text(text)
    argv = ["x", "add", "0.15.0", "--name", "GPU suite on the card", "--command", "c", "--card", "a card", "--commit", "1234567",
            "--log", str(tmp_path / "first"), "--repeat", "b", str(tmp_path / "again"), "busy", "--note", "Run in two parts."]
    monkeypatch.setattr("sys.argv", argv)
    rr.main()
    rec = json.loads((tmp_path / "0.15.0.json").read_text())
    assert rec["suites"][0]["note"] == "Run in two parts. b failed at first and passed when repeated: busy."
    about = lambda: [p for p in rr.problems(rec) if "GPU suite on the card" in p]
    assert about() == []
    rec["suites"][0]["note"] = "Run in two parts."
    assert len(about()) == 1
    monkeypatch.setattr("sys.argv", [*argv, "--stopped", str(tmp_path / "first"), "slow"])
    with pytest.raises(SystemExit):                                          # one log for two purposes
        rr.main()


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
