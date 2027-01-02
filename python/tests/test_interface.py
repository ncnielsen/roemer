"""Tests of the interface of 0.10 (interface review B11): run files as a path or text=, the structured check(),
typed exceptions, FileNotFoundError, waves() of a Results, the registry's pieces from Python. Run with pytest after
`maturin develop` or installing the wheel."""

import warnings
from pathlib import Path

import numpy as np
import pytest

import roemer as nr

REPO = Path(__file__).resolve().parents[2]
BINARY = REPO / "verification" / "orbiting-binary" / "results" / "binary_r1m.h5"

BASE = """format = 4
defaults = "0.17"
system = "fluid"
[grid]
spacing = 1.0
points = 21
[gauge]
eta = 2.0
[evolution]
t_end = 1.0
[evolution.damping]
kappa1 = 0.02
"""
ATMOSPHERE = "[fluid.atmosphere]\nrho_atm = 1e-10\n"
SLY = '[fluid.eos]\nkind = "piecewise"\nname = "sly"\ngamma_th = 1.8\n' + ATMOSPHERE

STAR = BASE + ATMOSPHERE + """[fluid.eos]
kind = "gamma_law"
gamma = 2.0
[initial_data]
kind = "tov"
rho_c = 1.28e-3
k = 100.0
[[observe]]
kind = "fluid"
every = 0.5
"""


def test_exceptions_hierarchy():
    for e in (nr.RunFileError, nr.DeviceError, nr.InitialDataError, nr.CheckpointError, nr.RunError, nr.OutputError, nr.WaveformError, nr.ExtensionError):
        assert issubclass(e, nr.RoemerError)
    # the classes of 0.9 still catch them
    for e in (nr.RunFileError, nr.DeviceError, nr.OutputError, nr.WaveformError):
        assert issubclass(e, ValueError)
    for e in (nr.InitialDataError, nr.CheckpointError, nr.RunError, nr.ExtensionError):
        assert issubclass(e, RuntimeError)


def test_the_package_that_held_the_folder_before_is_named(monkeypatch):
    """numerical-relativity up to 0.16.1 also owns roemer/__init__.py: removing it takes the file away."""
    from importlib import metadata

    asked = []
    monkeypatch.setattr(metadata, "version", lambda name: asked.append(name) or "0.16.1")
    with pytest.warns(UserWarning, match="pip uninstall numerical-relativity"):
        nr._warn_of_the_old_package()
    assert asked == ["numerical-relativity"]


def test_only_the_file_is_positional():
    """Every other argument is given by its name, so that one can be added or moved later."""
    import inspect

    for f, first in ((nr.check, "path"), (nr.run, "path"), (nr.load, "path"), (nr.waves, "results")):
        p = inspect.signature(f).parameters
        assert [k for k, v in p.items() if v.kind is not v.KEYWORD_ONLY] == [first], f.__name__
    with pytest.raises(TypeError):
        nr.run("star.toml", "results")
    with pytest.raises(TypeError):
        nr.waves(BINARY, 1.01)


def test_what_is_returned_cannot_be_reassigned():
    import dataclasses

    c = nr.check(text=STAR)
    r = nr.load(BINARY)
    w = nr.waves(r, mass=1.01, order=1)
    for x, field in ((c, "name"), (c.grid, "points"), (r, "series"), (w, "e_rad")):
        with pytest.raises(dataclasses.FrozenInstanceError):
            setattr(x, field, None)


def test_every_kind_of_the_core_has_a_class():
    """The kinds that python/src/lib.rs gives (`kind_of`) are those of the classes, each class once."""
    import re

    rust = (REPO / "python" / "src" / "lib.rs").read_text()
    body = rust[rust.index("pub fn kind_of") :]
    body = body[: body.index("\n}\n")]
    kinds = set(re.findall(r'=> "(\w+)"', body))
    assert kinds == set(nr._ERRORS) and len(set(nr._ERRORS.values())) == len(kinds)


def test_check_structured(tmp_path):
    f = tmp_path / "star.toml"
    f.write_text(STAR)
    for c in (nr.check(f), nr.check(str(f)), nr.check(text=STAR, name="star")):
        assert isinstance(c, nr.Check)
        assert c.name == "star" and c.format == "format 4" and c.kind == "tov" and c.device == "cpu"
        assert c.grid == nr.Grid(levels=1, points=21, spacing=1.0, finest_spacing=1.0, centre=(0.0, 0.0, 0.0), periodic=False, follow=False, adaptive=False, chains_first_level=None)
        assert c.observers == ["fluid"] and c.sections == [] and c.notes == []
        assert c.memory_gb > 0 and c.layout_checked and not c.data_checked
        assert str(c).startswith("format 4: 1 level(s) of 21³") and c.description in str(c)
        assert c.as_dict()["grid"]["points"] == 21
    assert nr.check(text=STAR).name == "run"
    assert nr.check(f, data=True).data_checked


def test_forms_of_0_9_are_gone(tmp_path):
    # 0.10 still took these with a DeprecationWarning; 0.11 refuses them
    with pytest.raises(TypeError, match="text="):
        nr.check(STAR)
    with pytest.raises(TypeError, match="text="):
        nr.run(STAR, out=tmp_path)
    c = nr.check(text=STAR)
    with pytest.raises(AttributeError):
        c.startswith("format 4: ")
    with pytest.raises(TypeError):
        "21³" in c
    with pytest.raises(TypeError):
        nr.waves(path=BINARY, mass=1.01)
    # a path and text= give no warning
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
    with pytest.raises(nr.RunFileError, match="format"):
        nr.check(text="a = 1")
    with pytest.raises(nr.RunFileError, match="not a kind this program knows"):
        nr.check(text=STAR.replace('kind = "tov"', 'kind = "nothing"'))


def test_gpu_file_without_gpu_is_a_warning():
    if nr.gpu_available():
        pytest.skip("a GPU is present")
    c = nr.check(text=STAR + '[device]\nkind = "gpu"\n')
    assert c.device == "gpu" and any("no usable graphics card" in w for w in c.warnings), c.warnings


def test_registry_pieces_parse():
    """The built-in registry's pieces read from Python as from roemer (0.10)."""
    boson = BASE.replace('"fluid"', '"complex_scalar"') + '[complex_scalar]\npotential = "mini"\n[initial_data]\nkind = "boson_star"\n[[initial_data.star]]\ncentral_amplitude = 0.05\nposition = [0.0, 0.0, 0.0]\n[[observe]]\nkind = "noether"\nevery = 0.5\n'
    c = nr.check(text=boson)
    assert c.kind == "boson_star" and c.observers == ["noether"]
    proca = BASE.replace('"fluid"', '"proca"') + '[initial_data]\nkind = "proca_star"\n[[initial_data.star]]\nfrequency = 0.9\nposition = [0.0, 0.0, 0.0]\n'
    assert nr.check(text=proca).kind == "proca_star"
    fuka = BASE + '[initial_data]\nkind = "fuka"\nfile = "bns.values"\n' + SLY
    assert nr.check(text=fuka).kind == "fuka"
    # [neutrinos] and the tabulated equation of state are known: the messages are about this file's settings
    tov = BASE + ATMOSPHERE + '[initial_data]\nkind = "tov"\nrho_c = 1.28e-3\n'
    with pytest.raises(nr.RunFileError, match="needs a tabulated equation of state"):
        nr.check(text=STAR + '[neutrinos]\nscheme = "leakage"\n[[observe]]\nkind = "neutrinos"\nevery = 1.0\n')
    said = nr.check(text=tov + '[fluid.eos]\nkind = "tabulated"\ntable = "missing_table.h5"\n').notes
    assert any("[fluid.eos] table = missing_table.h5: not here, not checked" in n for n in said), said
    with pytest.raises(nr.InitialDataError, match="missing_table.h5: there is no such file"):
        nr.check(text=tov + '[fluid.eos]\nkind = "tabulated"\ntable = "missing_table.h5"\n', data=True)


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
    # a file that is not there is refused before anything is computed; one that is not what it should be, when it is read
    fuka = BASE + '[initial_data]\nkind = "fuka"\nfile = "' + str(tmp_path / "none.values") + '"\n' + SLY
    with pytest.raises(nr.RunFileError, match="there is no such file"):
        nr.run(text=fuka, out=tmp_path / "f", name="fuka", progress=lines.append)
    (tmp_path / "none.values").write_bytes(b"not a values file")
    with pytest.raises(nr.InitialDataError):
        nr.run(text=fuka, out=tmp_path / "f", name="fuka", progress=lines.append)
    # a checkpoint that cannot be read
    ck = tmp_path / "c" / "checkpoints"
    ck.mkdir(parents=True)
    (ck / "star.ckpt").write_bytes(b"not a checkpoint")
    with pytest.raises(nr.CheckpointError, match="ckpt"):
        nr.run(text=STAR, out=tmp_path / "c", name="star", progress=lines.append)


def test_runs_from_texts_do_not_replace_each_other(tmp_path):
    """A loop over texts without names kept the last result only, without a word."""
    quiet = lambda line: None
    other = STAR.replace("rho_c = 1.28e-3", "rho_c = 1.4e-3")
    for name in ({}, {"name": "star"}):
        h5 = nr.run(text=STAR, out=tmp_path, progress=quiet, **name)
        first = h5.read_bytes()
        with pytest.raises(nr.OutputError, match="nothing run: .*another run.*name="):
            nr.run(text=other, out=tmp_path, progress=quiet, **name)
        assert h5.read_bytes() == first
        # the same run again, also with a comment more
        assert nr.run(text=STAR + "# the same\n", out=tmp_path, progress=quiet, **name) == h5
    a, b = (nr.load(nr.run(text=t, out=tmp_path, name=n, progress=quiet)) for t, n in ((STAR, "a"), (other, "b")))
    assert a.attrs["run_file"] == STAR and b.attrs["run_file"] == other


def test_a_run_does_not_replace_a_file_that_it_reads(tmp_path):
    data = tmp_path / "data.h5"
    data.write_bytes(b"values")
    fuka = BASE + f'[initial_data]\nkind = "fuka"\nfile = "{data}"\n' + SLY
    with pytest.raises(nr.OutputError, match="nothing written: .*reads"):
        nr.run(text=fuka, out=tmp_path, name="data", progress=lambda line: None)
    assert data.read_bytes() == b"values"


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
    np.testing.assert_array_equal(a.e_rad, b.e_rad)
    np.testing.assert_array_equal(a.strain[(2, 2)], b.strain[(2, 2)])
