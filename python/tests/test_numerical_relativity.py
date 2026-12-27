"""Tests of the Python interface (roadmap 7i). Run with pytest after `maturin develop` or installing the wheel;
the waves test needs the repository (verification/orbiting-binary/results/binary_r1m.h5) and the `roemer` binary
(target/release/roemer, or ROEMER=path) for the comparison."""

import logging
import os
import re
import subprocess
from pathlib import Path

import numpy as np
import pytest

import numerical_relativity as nr

REPO = Path(__file__).resolve().parents[2]

STAR = """format = 4
defaults = "0.17"
system = "fluid"
[grid]
spacing = 1.0
points = 21
[initial_data]
kind = "tov"
rho_c = 1.28e-3
k = 100.0
[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[fluid.atmosphere]
rho_atm = 1e-10
[gauge]
eta = 2.0
[evolution]
t_end = 2.0
[evolution.damping]
kappa1 = 0.02
[[observe]]
kind = "fluid"
every = 0.5
[[observe]]
kind = "constraints"
every = 1.0
r_out = 8.0
"""


def test_version_and_extensions():
    assert re.fullmatch(r"\d+\.\d+\.\d+.*", nr.version())
    assert nr.__version__ == nr.version()
    assert isinstance(nr.extensions(), list)
    assert isinstance(nr.gpu_available(), bool)


def test_check_good_and_bad(tmp_path):
    f = tmp_path / "star.toml"
    f.write_text(STAR)
    for d in (nr.check(f), nr.check(str(f)), nr.check(text=STAR)):
        assert str(d).startswith("format 4: 1 level(s) of 21³"), d
    with pytest.raises(ValueError, match="points"):
        nr.check(text=STAR.replace("points = 21", 'points = "many"'))
    with pytest.raises(ValueError, match="format"):
        nr.check(text="a = 1")
    with pytest.raises(FileNotFoundError):
        nr.check(str(tmp_path / "missing.toml"))


def test_run_and_load(tmp_path, caplog):
    f = tmp_path / "star.toml"
    f.write_text(STAR)
    lines = []
    h5 = nr.run(f, out=tmp_path / "results", progress=lines.append)
    assert h5 == tmp_path / "results" / "star.h5" and h5.exists()
    assert any("completed" in l for l in lines), lines
    res = nr.load(h5)
    assert set(res.series) == {"fluid", "constraints"}
    fl = res.series["fluid"]
    assert list(fl) == ["t", "rho_c", "rho_max", "rest_mass", "alpha_c"]
    assert isinstance(fl["t"], np.ndarray) and fl["t"].dtype == np.float64
    np.testing.assert_allclose(fl["t"], [0.0, 0.5, 1.0, 1.5, 2.0], atol=0.3)
    assert abs(fl["rho_c"][0] - 1.28e-3) < 1e-4
    assert res.attrs["run_file"] == STAR and re.fullmatch(r"\d+\.\d+\.\d+.*", res.attrs["version"])  # the core's version, not the Python package's
    assert res["fluid"] is fl
    assert "fluid: 5 samples" in repr(res)
    # running again: the run is complete, its output is rewritten from the same run file; logging by default
    with caplog.at_level(logging.INFO, logger="numerical_relativity"):
        nr.run(f, out=tmp_path / "again")
    assert any("completed" in r.getMessage() for r in caplog.records)
    np.testing.assert_array_equal(nr.load(tmp_path / "again" / "star.h5").series["fluid"]["rho_c"], fl["rho_c"])


def test_run_errors(tmp_path):
    f = tmp_path / "bad.toml"
    f.write_text(STAR.replace("points = 21", 'points = "many"'))
    with pytest.raises(ValueError, match="points"):
        nr.run(f, out=tmp_path)
    # an unknown initial-data kind: since 0.10 the reader (the registry) refuses it, so it is a run-file error
    # (ValueError); before, the run failed (RuntimeError)
    f.write_text(STAR.replace('kind = "tov"', 'kind = "nothing"'))
    with pytest.raises(ValueError, match="nothing"):
        nr.run(f, out=tmp_path)
    g = tmp_path / "star.toml"
    g.write_text(STAR)
    with pytest.raises(ValueError, match="device"):
        nr.run(g, out=tmp_path, device="tpu")
    if not nr.gpu_available():
        with pytest.raises(ValueError, match="no GPU"):
            nr.run(g, out=tmp_path, device="gpu")
        # a run file asking for the GPU falls back to the processor
        g.write_text(STAR.replace("t_end = 2.0", "t_end = 1.0") + '[device]\nkind = "gpu"\n')
        lines = []
        nr.run(g, out=tmp_path / "fallback", progress=lines.append)
        assert "none is present" in lines[0]


def test_progress_exception_stops_the_run(tmp_path):
    f = tmp_path / "star.toml"
    f.write_text(STAR)

    def stop(line):
        raise KeyError("stop here")

    with pytest.raises(KeyError, match="stop here"):
        nr.run(f, out=tmp_path, progress=stop)


BINARY = REPO / "verification" / "orbiting-binary" / "results" / "binary_r1m.h5"


@pytest.mark.skipif(not BINARY.exists(), reason="needs the repository's Study 3 results")
def test_waves_equal_roemer(tmp_path):
    w = nr.waves(BINARY, mass=1.01, order=1)
    assert list(w.radii) == [30.0, 40.0, 50.0] and w.l_max == 4 and w.resampled
    assert len(w.modes) == 21 and w.modes[0] == (2, -2)
    assert w.psi4[(2, 2)].dtype == np.complex128 and len(w.psi4[(2, 2)]) == len(w.u)
    assert w.strain[(2, 2)].shape == w.u.shape
    exe = os.environ.get("ROEMER", str(REPO / "target" / "release" / "roemer"))
    if not Path(exe).exists():
        pytest.skip("no roemer binary to compare with")
    csv = tmp_path / "w.csv"
    out = subprocess.run([exe, "waves", str(BINARY), "--mass", "1.01", "--order", "1", "--out", str(csv)], capture_output=True, text=True, check=True).stdout
    # the printed numbers (7 significant digits) are those of the Python result
    per_r = re.findall(r"r = (\S+): E_rad = (\S+), J_z,rad = (\S+)", out)
    assert len(per_r) == 3
    for k, (r, e, j) in enumerate(per_r):
        assert float(r) == w.radii[k]
        assert float(e) == float(f"{w.e_rad[k]:.6e}")
        assert float(j) == float(f"{w.j_z[k]:.6e}")
    e, j = re.search(r"extrapolated \(order 1\): E_rad = (\S+), J_z,rad = (\S+)", out).groups()
    assert float(e) == float(f"{w.e_rad_inf:.6e}") and float(j) == float(f"{w.j_z_inf:.6e}")
    # the CSV has every value in full precision: identical to the arrays
    data = np.loadtxt(csv, delimiter=",", skiprows=1)
    np.testing.assert_array_equal(data[:, 0], w.u)
    for k, lm in enumerate(w.modes):
        np.testing.assert_array_equal(data[:, 1 + 4 * k] + 1j * data[:, 2 + 4 * k], w.psi4[lm])
        np.testing.assert_array_equal(data[:, 3 + 4 * k] + 1j * data[:, 4 + 4 * k], w.strain[lm])


def test_waves_errors():
    if not BINARY.exists():
        pytest.skip("needs the repository's Study 3 results")
    with pytest.raises(ValueError, match="no series"):
        nr.waves(BINARY, mass=1.0, series="nothing")
    w = nr.waves(BINARY, mass=1.01, order=3)
    assert w.e_rad_inf is None and w.u is None and len(w.e_rad) == 3
