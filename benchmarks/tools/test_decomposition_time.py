"""Tests of decomposition_time.py: `python -m pytest benchmarks/tools/test_decomposition_time.py`, or run this file."""
import json
import tempfile
from pathlib import Path

import decomposition_time as dt
import domain_decomposition_model as model


def line(layout, merged, seconds, path="one", digest="a"):
    return {"kind": "layout", "layout": layout, "merged": merged, "path": path, "cards": 1, "coarse_step_M": 0.5, "step_s": [99.0, seconds, seconds],
            "ns_per_point_stage": 1.0, "memory_driver": [1e9], "finite": True, "digest": digest, "shift_download_s": 0.0}


def runs(lines):
    with tempfile.TemporaryDirectory() as d:
        path = Path(d) / "times.jsonl"
        path.write_text("".join(json.dumps(x) + "\n" for x in lines))
        return dt.read([path])


def test_schedules():
    r1 = model.Run(2.0, 81, 45, 7)
    assert r1.phases() == dt.R1_PHASES and sum(dt.R1_PHASES) == 250
    assert [len(dt.SCHEDULES[k]) for k in ("A", "B")] == [7, 6]


def test_the_first_step_is_not_counted_and_the_mark():
    # 6 s per M throughout: 1500 s, half the measured time
    text, met = dt.report(runs([line("R1", k, 3.0) for k in range(4)]))
    assert "1500 s" in text and "MISSED" in text and met is False
    # 3043 s in 250 M, 9.9 % and 10.1 % off
    for factor, expected in ((1.0, True), (1.099, True), (0.901, True), (1.101, False)):
        assert dt.report(runs([line("R1", k, 3043 / 250 * 0.5 * factor) for k in range(4)]))[1] is expected


def test_blocks_do_not_decide_the_mark():
    assert dt.report(runs([line("R1", k, 6.086, "blocks") for k in range(4)]))[1] is None


def test_a_phase_that_does_not_fit():
    refused = {"kind": "layout", "layout": "B", "merged": 5, "path": "blocks", "cards": 1, "refused": "too large"}
    found = runs([line("B", k, 1.0, "blocks") for k in range(4)] + [refused])
    assert dt.whole_run(found["B", "blocks", 1], dt.SCHEDULES["B"]) == (None, [5])    # phase 4 has no length
    assert "too large" in dt.report(found)[0]
    # a refusal after a measurement changes nothing
    assert "step_s" in runs([line("B", 5, 1.0, "blocks"), refused])["B", "blocks", 1][5]


def test_states_that_differ():
    assert dt.differing(runs([line("A", 0, 1.0), line("A", 0, 1.0, "blocks", "b")])) == [("A", 0)]
    assert dt.differing(runs([line("A", 0, 1.0), line("A", 0, 1.0, "blocks")])) == []


def test_a_run_of_known_time():
    found = runs([line("R1", 0, 1.0), line("R1", 1, 2.0)])    # 13 M at 2 s per M, 47 at 4: 214 s
    log = "x: time per phase: evolution: {} s (97.6%); observer horizon: 0.5 s (2.2%)"
    for seconds, met in ((214.0, True), (195.0, True), (237.0, True), (194.0, False), (238.5, False)):
        text, said = dt.report(found, [("one", 1, log.format(seconds))])
        assert said is met and "3043" not in text
    assert dt.report(found, [("one", 1, "stopped")])[1] is None and dt.report(found, [("two", 2, log.format(214.0))])[1] is None
    assert dt.report(found, [("one", 1, log.format(300.0)), ("two", 2, "")])[1] is False


def test_a_valid_time():
    good = line("C2", 0, 100.0, "blocks")
    assert dt.not_valid(good) is None    # the first step, 99 s, is not looked at when two are counted
    assert dt.not_valid({**good, "step_s": [90.0, 100.0, 103.5]}) and dt.not_valid({**good, "step_s": [90.0, 100.0]}) and dt.not_valid({**good, "step_s": [100.0]})
    assert dt.not_valid({**good, "step_s": [98.0, 100.0]}) is None
    assert dt.not_valid({**good, "finite": False}) and dt.not_valid({**good, "digest": ""})
    assert "single counted" in dt.report(runs([{**good, "step_s": [98.0, 100.0]}]))[0]


def test_two_computers_are_not_two_cards():
    found = runs([line("A", 0, 1.0, "blocks"), {**line("A", 0, 2.0, "blocks"), "computers": 2}])
    assert set(found) == {("A", "blocks", 1), ("A", "two", 1)}


if __name__ == "__main__":
    for name, test in list(globals().items()):
        if name.startswith("test_"):
            test()
            print(name, "ok")
