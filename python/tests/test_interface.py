"""Tests of the interface of 0.10 (interface review B11): run files as a path or text=, the structured check(),
typed exceptions, FileNotFoundError, waves() of a Results, the registry's pieces from Python. Run with pytest after
`maturin develop` or installing the wheel."""

import warnings
from pathlib import Path

import numpy as np
import pytest

import numerical_relativity as nr

REPO = Path(__file__).resolve().parents[2]
BINARY = REPO / "studies" / "orbiting-binary" / "results" / "binary_r1m.h5"

BASE = """format = 2
[grid]
spacing = 1.0
points = 21
[evolution]
t_end = 1.0
"""

STAR = BASE + """[initial_data]
kind = "tov"
rho_c = 1.28e-3
[[observe]]
kind = "fluid"
every = 0.5
"""


def test_exceptions_hierarchy():
    for e in (nr.RunFileError, nr.DeviceError, nr.InitialDataError, nr.CheckpointError, nr.RunError, nr.OutputError, nr.WaveformError):
        assert issubclass(e, nr.RoemerError)
    # the classes of 0.9 still catch them
    for e in (nr.RunFileError, nr.DeviceError, nr.OutputError, nr.WaveformError):
        assert issubclass(e, ValueError)
    for e in (nr.InitialDataError, nr.CheckpointError, nr.RunError):
        assert issubclass(e, RuntimeError)
    import roemer

    assert roemer.RunFileError is nr.RunFileError and roemer.Check is nr.Check


def test_check_structured(tmp_path):
    f = tmp_path / "star.toml"
    f.write_text(STAR)
    for c in (nr.check(f), nr.check(str(f)), nr.check(text=STAR, name="star")):
        assert isinstance(c, nr.Check)
        assert c.name == "star" and c.format == "format 2" and c.kind == "tov" and c.device == "cpu"
        assert c.grid == nr.Grid(levels=1, points=21, spacing=1.0, finest_spacing=1.0, centre=(0.0, 0.0, 0.0), periodic=False, follow=False, adaptive=False, chains_from=None)
        assert c.observers == ["fluid"] and c.sections == [] and c.notes == []
        assert c.memory_gb > 0 and c.layout_checked and not c.data_checked
        assert str(c).startswith("format 2: 1 level(s) of 21³") and c.description in str(c)
        assert c.as_dict()["grid"]["points"] == 21
    assert nr.check(text=STAR).name == "run"
    assert nr.check(f, data=True).data_checked


def test_check_compatibility(tmp_path):
    # the text as the first argument, and the string methods of the old result: still working, with a warning
    with pytest.warns(DeprecationWarning, match="text="):
        c = nr.check(STAR)
    with pytest.warns(DeprecationWarning, match="Check"):
        assert c.startswith("format 2: ")
    with pytest.warns(DeprecationWarning):
        assert "21³" in c
    with pytest.raises(AttributeError):
        c.no_such_attribute
    # a path gives no warning
    f = tmp_path / "star.toml"
    f.write_text(STAR)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        nr.check(f)
        nr.check(text=STAR)


def test_missing_files_and_arguments(tmp_path):
    for p in (tmp_path / "missing.toml", str(tmp_path / "missing.toml")):
        with pytest.raises(FileNotFoundError):
            nr.check(p)
        with pytest.raises(FileNotFoundError):
            nr.run(p, out=tmp_path)
    with pytest.raises(FileNotFoundError):
        nr.load(tmp_path / "missing.h5")
    with pytest.raises(FileNotFoundError):
        nr.waves(tmp_path / "missing.h5", mass=1.0)
    with pytest.raises(TypeError):
        nr.check()
    with pytest.raises(TypeError):
        nr.check(tmp_path / "x.toml", text=STAR)


def test_check_errors_are_typed():
    with pytest.raises(nr.RunFileError, match="points"):
        nr.check(text=STAR.replace("points = 21", 'points = "many"'))
    with pytest.raises(nr.RunFileError, match="not a format-2 run file"):
        nr.check(text="a = 1")
    with pytest.raises(nr.RunFileError, match="not a kind this program knows"):
        nr.check(text=STAR.replace('kind = "tov"', 'kind = "nothing"'))


def test_gpu_file_without_gpu_is_a_warning():
    if nr.gpu_available():
        pytest.skip("a GPU is present")
    c = nr.check(text=STAR.replace("t_end = 1.0", 't_end = 1.0\ndevice = "gpu"'))
    assert c.device == "gpu" and any("no usable graphics card" in w for w in c.warnings), c.warnings


def test_registry_pieces_parse():
    """The built-in registry's pieces read from Python as from roemer (0.10)."""
    boson = BASE + '[initial_data]\nkind = "boson_star"\npotential = "mini"\n[[initial_data.star]]\ncentral_amplitude = 0.05\nposition = [0.0, 0.0, 0.0]\n[[observe]]\nkind = "noether"\nevery = 0.5\n'
    c = nr.check(text=boson)
    assert c.kind == "boson_star" and c.observers == ["noether"]
    proca = BASE + '[initial_data]\nkind = "proca_star"\n[[initial_data.star]]\nfrequency = 0.9\nposition = [0.0, 0.0, 0.0]\n'
    assert nr.check(text=proca).kind == "proca_star"
    fuka = BASE + '[initial_data]\nkind = "fuka"\nfile = "bns.values"\n[fluid]\neos = "sly"\ngamma_th = 1.8\n'
    assert nr.check(text=fuka).kind == "fuka"
    # [neutrinos] and the tabulated equation of state are known: the messages are about this file's settings
    tov = BASE + '[initial_data]\nkind = "tov"\nrho_c = 1.28e-3\n'
    with pytest.raises(nr.RunFileError, match="needs a tabulated equation of state"):
        nr.check(text=tov + '[neutrinos]\nscheme = "leakage"\n[[observe]]\nkind = "neutrinos"\nevery = 1.0\n')
    with pytest.raises(nr.RunFileError, match="missing_table.h5"):
        nr.check(text=tov + '[fluid.eos]\nkind = "tabulated"\ntable = "missing_table.h5"\n')


def test_run_text_and_errors(tmp_path):
    lines = []
    h5 = nr.run(text=STAR, out=tmp_path / "r", name="from_text", progress=lines.append)
    assert h5 == tmp_path / "r" / "from_text.h5" and h5.exists()
    assert nr.load(h5).attrs["run_file"] == STAR
    assert nr.run(text=STAR, out=tmp_path / "r2", progress=lines.append).name == "run.h5"
    with pytest.raises(nr.RunFileError, match="points"):
        nr.run(text=STAR.replace("points = 21", 'points = "many"'), out=tmp_path)
    with pytest.raises(nr.DeviceError, match="device"):
        nr.run(text=STAR, out=tmp_path, device="tpu")
    # initial data that cannot be set up: a FUKA values file that is not there
    fuka = BASE + '[initial_data]\nkind = "fuka"\nfile = "' + str(tmp_path / "none.values") + '"\n[fluid]\neos = "sly"\ngamma_th = 1.8\n'
    with pytest.raises(nr.InitialDataError):
        nr.run(text=fuka, out=tmp_path / "f", name="fuka", progress=lines.append)
    # a checkpoint that cannot be read
    ck = tmp_path / "c" / "checkpoints"
    ck.mkdir(parents=True)
    (ck / "star.ckpt").write_bytes(b"not a checkpoint")
    with pytest.raises(nr.CheckpointError, match="ckpt"):
        nr.run(text=STAR, out=tmp_path / "c", name="star", progress=lines.append)


def test_load_errors(tmp_path):
    bad = tmp_path / "bad.h5"
    bad.write_bytes(b"not HDF5")
    with pytest.raises(nr.OutputError):
        nr.load(bad)


def test_waves_of_results(tmp_path):
    h5 = nr.run(text=STAR, out=tmp_path, name="star", progress=lambda l: None)
    res = nr.load(h5)
    with pytest.raises(nr.OutputError, match="no series"):
        nr.waves(res, mass=1.0)
    with pytest.raises(TypeError):
        nr.waves(res)
    if not BINARY.exists():
        pytest.skip("needs the repository's Study 3 results")
    a = nr.waves(nr.load(BINARY), mass=1.01, order=1)
    b = nr.waves(BINARY, mass=1.01, order=1)
    with pytest.warns(DeprecationWarning, match="path="):
        c = nr.waves(path=BINARY, mass=1.01, order=1)
    for w in (b, c):
        np.testing.assert_array_equal(a.e_rad, w.e_rad)
        np.testing.assert_array_equal(a.strain[(2, 2)], w.strain[(2, 2)])
