"""Tests of domain_decomposition_model.py: `python -m pytest benchmarks/tools/test_domain_decomposition_model.py`, or run this file."""
from math import inf

import domain_decomposition_model as model

R, H = "RTX 4090", "H100"


def test_one_card_is_within_ten_percent_of_the_measured_times():
    for name, measured in model.MEASURED.items():
        for k, m in enumerate(measured):
            assert abs(model.seconds_per_m(model.RUNS[name], k, [R], model.PCIE) / m - 1) < 0.1, (name, k)


def test_a_faster_connection_is_never_slower():
    for (name, cards), speeds in model.planned().items():
        for network in (True, False):       # (the delay differs)
            known = [g for g in sorted(speeds) if g == inf or speeds[g][0]["network"] == network]
            for a, b in zip(known, known[1:]):
                assert all(q["step_s"] <= 1.005 * p["step_s"] for p, q in zip(speeds[a], speeds[b])), (name, cards, a, b)


def test_between_planned_speeds():
    slow, mid, fast = (model.whole_run(model.B, [R] * 2, g)[0] for g in (1.5, 1.55, 1.6))
    assert slow > mid > fast
    for cards, g in (([R] * 2, 0.5), ([R] * 3, 10)):
        try:
            model.whole_run(model.B, cards, g)
        except (KeyError, ValueError):
            continue
        raise AssertionError(f"{cards} at {g} Gbit/s was not planned")


def test_what_fits():
    assert not model.fits(model.B, [R]) and model.fits(model.B, [R] * 2) and model.fits(model.B, [R, "RX 9070 XT"])
    assert model.fits(model.C, [H] * 2) and not model.fits(model.C, [H])


if __name__ == "__main__":
    for name, test in list(globals().items()):
        if name.startswith("test_"):
            test()
            print(name, "ok")
