"""The judge on made-up runs: a good one passes, each fault is found by its own point."""
import copy
import numpy as np
from judge import J0, M0, judge


def run(eps):
    t = np.arange(66) * 1.536
    return dict(t=t, m=M0 * (1 + 1e-4 * (1 - np.exp(-t / 5)) + eps * 1e-5), j=J0 * (1 + eps * 1e-4 * t / 100), wt=t, w=1e-4 * np.exp(-((t - 35) / 5) ** 2), ct=t, H=np.full(66, 1e-5))


good = {"coarse": run(2), "fine": run(1), "filling-5": run(2)}
missed = lambda r: {k for k, ok, _ in judge(r) if not ok}
assert missed(good) == set()


def spoil(name, key, change):
    r = copy.deepcopy(good)
    r[name][key] = change(r[name][key])
    return missed(r)


ramp = np.linspace(0, 1, 66)
assert "a" in spoil("coarse", "m", lambda m: m * 1.001)
assert spoil("fine", "j", lambda j: j * (1 - 0.006 * ramp)) == {"b"}
assert spoil("fine", "j", lambda j: j * (1 - 0.001 * ramp)) == {"b"}  # worse than the coarse run
assert spoil("fine", "m", lambda m: m * (1 - 0.001 * ramp)) == {"c"}
assert "c" in spoil("fine", "m", lambda m: m * (1 + 0.02 * ramp))
assert spoil("filling-5", "w", lambda w: w * 1.02) == {"d"}
assert spoil("filling-5", "H", lambda h: h * 1.2) == {"d"}
assert "c" in spoil("fine", "m", lambda m: np.where(ramp > 0.9, np.nan, m))
print("the judge does what the plan says")
