"""The judge on made-up data: exact waves with a known error added. python3 -B test_judge.py (needs h5py; under a minute)"""
import contextlib
import functools
import io
import os
import tempfile

import h5py
import numpy as np

import judge
import rt

judge.END = 0.2
times = np.arange(0, 0.26, 0.005)
waves = {a: rt.Wave(float(a), -15.2, -14.6) for a in ("0.01", "0.1")}
for w in waves.values():
    slow = functools.lru_cache(None)(lambda t, l, u, shift, w=w, f=rt.Wave.at_infinity: f(w, np.array(t), l, u, shift))
    w.at_infinity = lambda t, l, u, shift, slow=slow: slow(tuple(t), l, u, shift)
rt.Wave = lambda A, *_: waves[f"{A:g}"]                    # not computed again in every test
exact = {(a, L): waves[a].at_infinity(times, L - 2, -15.0, shift=15.0) for a in waves for L in judge.LEVELS}


def made_up(folder, errors, half=1.0):
    """errors[a] = relative error of news and strain at l = 8, 12, 16, put on the mode (3, 1) at one time."""
    for a, w in waves.items():
        for tag, L, e in [(f"l{L}", L, x) for L, x in zip(judge.LEVELS, errors[a])] + [("l16_half", 16, errors[a][2] * half)]:
            news, strain = exact[a, L]
            os.makedirs(f"{folder}/a{a}/{tag}")
            with h5py.File(f"{folder}/a{a}/{tag}/CharacteristicExtractReduction.h5", "w") as f:
                for name, y in (("News", news), ("Strain", strain)):
                    y = np.c_[np.zeros((len(times), 4)), y]           # their tables begin with l = 0
                    top = abs(y[times <= judge.END]).max()
                    y[20, 9 + 3 + 1] += e * top
                    f[f"SpectreR0015.cce/{name}"] = np.c_[times, np.stack([y.real, y.imag], 2).reshape(len(times), -1)]


def run(errors, half=1.0, drop=None):
    with tempfile.TemporaryDirectory() as d:
        made_up(d, errors, half)
        if drop:
            os.remove(f"{d}/{drop}/CharacteristicExtractReduction.h5")
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            code = judge.main(d)
        return code, out.getvalue()


strong = (1e-5, 1e-7, 1e-9)
code, text = run({"0.01": (2e-9, 3e-9, 5e-9), "0.1": strong})
print(text)
assert code == 0 and "alike: neither falls" in text and "news 5.00e-09 (l = 3, t = 0.10)" in text, text
assert text.count("MISSED") == 2 and "the step does not decide" in text
code, text = run({"0.01": (1e-6, 5e-8, 5e-10), "0.1": strong})
assert code == 0 and "ours alone" in text and "MISSED" not in text
code, text = run({"0.01": (2e-7, 3e-7, 5e-7), "0.1": strong})
assert "both miss, but not alike" in text and "MISSED 10a" in text
code, text = run({"0.01": (2e-9, 3e-9, 5e-9), "0.1": strong}, half=0.2)
assert code == 2 and "THE STEP DECIDES" in text and "ANSWER" not in text
code, text = run({"0.01": (2e-9, 3e-9, 5e-9), "0.1": strong}, drop="a0.01/l12")
assert code == 2 and "not there" in text and "ANSWER" not in text
assert judge.word((1e-7, 1e-8, 1e-10), (1e-7, 1e-7, 1e-7)) == "only theirs misses"
assert "not finite" in judge.word((1, 1, 1), (np.inf, 1, 1))
print("the judge does what the plan says")
