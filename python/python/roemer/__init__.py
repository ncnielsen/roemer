"""Numerical relativity from Python.

The Python interface to Roemer, the numerical-relativity software (https://numericalsolution.com): check and run
run files, read their results as NumPy arrays, and analyse gravitational waveforms. The simulations
themselves run in the compiled Rust code, on the processor or on a GPU (CUDA or HIP), exactly as with the
``roemer`` program; the results are computationally equivalent (identical to the last bit).

Typical use::

    import roemer as nr

    c = nr.check("star.toml")           # a Check: c.kind, c.grid, c.memory_gb, c.warnings; RunFileError if wrong
    h5 = nr.run("star.toml")            # results/star.h5 (resumable, progress through logging)
    res = nr.load(h5)
    res.series["fluid"]["rho_c"]        # a NumPy array
    w = nr.waves(res, mass=1.0)         # radiated energy, modes and strain at infinity

A run file is given as a path (``str`` or :class:`pathlib.Path`) or as its text with ``text=``. Progress lines of
:func:`run` go to the logger ``"roemer"`` (level INFO) unless a ``progress`` callable is given.
Errors are :class:`RoemerError` and its subclasses (:class:`RunFileError`, :class:`InitialDataError`,
:class:`CheckpointError`, …); a missing file is :class:`FileNotFoundError`.
"""

from __future__ import annotations

import dataclasses
import logging
import os
import warnings
from contextlib import contextmanager
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Dict, Iterator, List, Optional, Tuple, Union

import numpy as np

from . import _core

__all__ = [
    "check",
    "run",
    "load",
    "waves",
    "version",
    "extensions",
    "gpu_available",
    "Check",
    "Grid",
    "Results",
    "Waves",
    "RoemerError",
    "RunFileError",
    "DeviceError",
    "InitialDataError",
    "CheckpointError",
    "RunError",
    "OutputError",
    "WaveformError",
    "ExtensionError",
]

__version__ = _core.version()

PathLike = Union[str, "os.PathLike[str]"]

logger = logging.getLogger("roemer")


def _warn_of_the_old_package() -> None:
    """The package numerical-relativity (up to 0.16.1) holds a file roemer/__init__.py too, and removing it removes ours."""
    from importlib import metadata

    try:
        old = metadata.version("numerical-relativity")
    except metadata.PackageNotFoundError:
        return
    warnings.warn(
        f"the package numerical-relativity {old} is installed beside roemer and shares the folder 'roemer' with it. Remove it, "
        "then install roemer again: pip uninstall numerical-relativity; pip install --force-reinstall --no-deps roemer",
        UserWarning,
        stacklevel=3,
    )


_warn_of_the_old_package()


# --- errors ---------------------------------------------------------------------------------------------------------


class RoemerError(Exception):
    """The base of the errors the software raises (a missing file is :class:`FileNotFoundError` instead)."""


class RunFileError(RoemerError, ValueError):
    """A run file that cannot be read or fails its checks (also a :class:`ValueError`)."""


class DeviceError(RoemerError, ValueError):
    """A device that cannot be used: ``device="gpu"`` without a GPU, an unknown device, or a GPU stepper that cannot be
    made (memory, the driver)."""


class InitialDataError(RoemerError, RuntimeError):
    """Initial data that cannot be set up (a solver that does not converge, a data file that does not fit)."""


class CheckpointError(RoemerError, RuntimeError):
    """A checkpoint that cannot be resumed (another run file's, another system's) or written."""


class RunError(RoemerError, RuntimeError):
    """A run that failed while evolving (also a :class:`RuntimeError`)."""


class OutputError(RoemerError, ValueError):
    """A run's output (HDF5) that cannot be read, a series it does not have, or a result that a run may not replace."""


class WaveformError(RoemerError, ValueError):
    """A ``waves`` series that cannot be analysed."""


class ExtensionError(RoemerError, RuntimeError):
    """An extension built into the module that cannot be registered (two of them claim one kind or table)."""


# The compiled core raises one exception, _core.CoreError(kind, message); the kind is that of the core's error
# (roemer_core::Error, one per variant: RunFile and Eos "run_file", InitialData, Checkpoint, Device, Output,
# Waveform, Extension "extensions"; Numerics and the rest "run").
_ERRORS = {
    "run_file": RunFileError,
    "device": DeviceError,
    "initial_data": InitialDataError,
    "checkpoint": CheckpointError,
    "run": RunError,
    "output": OutputError,
    "waveform": WaveformError,
    "extensions": ExtensionError,
}


@contextmanager
def _errors() -> Iterator[None]:
    try:
        yield
    except _core.CoreError as e:
        kind, msg = e.args if len(e.args) == 2 else ("", str(e))
        raise _ERRORS.get(kind, RoemerError)(msg) from None


# --- the module -----------------------------------------------------------------------------------------------------


def version() -> str:
    """The software's version, e.g. ``"0.18.0"``."""
    return _core.version()


def extensions() -> list:
    """The extensions built in, as a list of ``(name, description)`` pairs.

    Extensions add pieces to run files or read files of their own. They are compiled in; the Python
    module has none. Boson and Proca stars, FUKA data, tabulated equations of state and ``[neutrinos]`` are
    built in and need none.
    """
    return _core.extensions()


def gpu_available() -> bool:
    """True when a GPU (CUDA, or HIP in a HIP build) can be opened on this machine."""
    return _core.gpu_available()


def _missing(p: Path) -> FileNotFoundError:
    return FileNotFoundError(2, "no such run file", str(p))


def _read_run_file(path, text: Optional[str], name: Optional[str], caller: str) -> Tuple[str, str, str]:
    """``(text, name, folder)`` of a run file given as a path or with ``text=`` (the paths in it count from ``folder``).

    A string as the path that holds the text itself (a newline, or an ``=`` and no such file) raises a
    :class:`TypeError` that names ``text=``: give the text itself with ``text=``.
    """
    if text is not None:
        if path is not None:
            raise TypeError(f"{caller}(): give the run file as a path or as text=, not both")
        return str(text), name or "run", ""
    if path is None:
        raise TypeError(f"{caller}(): give the run file as a path, or its text with text=")
    if isinstance(path, os.PathLike):
        p = Path(path)
        if not p.exists():
            raise _missing(p)
        return p.read_text(), name or p.stem, str(p.parent)
    s = str(path)
    if "\n" not in s and Path(s).is_file():
        return Path(s).read_text(), name or Path(s).stem, str(Path(s).parent)
    if "\n" in s or "=" in s:
        raise TypeError(f"{caller}(): the first argument is a path; give a run file's text with {caller}(text=...)")
    raise _missing(Path(s))


@dataclass(frozen=True)
class Grid:
    """The ``[grid]`` of a run file, as :func:`check` reports it.

    ``levels`` levels of ``points`` points per side, the coarsest with ``spacing``, the finest with
    ``finest_spacing``; ``centre``; ``periodic``; whether the refined boxes ``follow`` the punctures or stars, are
    ``adaptive``, or hold one box per body from level ``chains_first_level`` on (the coarsest is level 1).
    """

    levels: int
    points: int
    spacing: float
    finest_spacing: float
    centre: Tuple[float, float, float]
    periodic: bool
    follow: bool
    adaptive: bool
    chains_first_level: Optional[int]


@dataclass(frozen=True)
class Check:
    """What :func:`check` finds in a run file.

    Attributes
    ----------
    name:
        The run's name (the file name without extension, or ``name=``).
    format:
        ``"format 4"``, or the name of the extension that reads the file.
    kind:
        The initial data's ``kind`` (``"tov"``, ``"punctures"``, ``"boson_star"``, …; ``None`` for an extension's
        file).
    description:
        The description ``roemer check`` prints: levels, points, memory, time step, observers. ``str(check)`` is
        ``format + ": " + description`` (``"format 4: …"``), as ``roemer check`` prints it after the file's name.
    grid:
        A :class:`Grid` (``None`` for an extension's file).
    memory_gb, available_gb:
        The processor memory the run needs, and what this machine has available (Linux), in GB.
    device:
        The run file's ``[device] kind``.
    observers, sections:
        The observers' kinds, in order, and the tables of the run file's extensions and modules (``neutrinos``, …).
    warnings:
        Problems that do not stop the check: more memory than the machine has (then the boxes are not laid out),
        a GPU file on a machine without a GPU.
    suggestions:
        Options that the file does not set, each with a value that was measured to be better for this kind of run, what it
        improved and what it costs. Nothing in the run changes unless you write the line into the file.
    without_advice:
        The numerical options that this run can use, its file does not set and for which there is no suggestion.
    notes:
        Which defaults and repaired faults are newer than the file's ``defaults``, and which of its files are not here.
    layout_checked, data_checked:
        Whether the boxes were laid out, and whether the initial data were set up (``data=True``).
    """

    name: str
    format: str
    kind: Optional[str]
    description: str
    grid: Optional[Grid]
    memory_gb: Optional[float]
    available_gb: Optional[float]
    device: Optional[str]
    observers: List[str] = field(default_factory=list)
    sections: List[str] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)
    suggestions: List[str] = field(default_factory=list)
    without_advice: List[str] = field(default_factory=list)
    notes: List[str] = field(default_factory=list)
    layout_checked: bool = False
    data_checked: bool = False

    def __str__(self) -> str:
        return f"{self.format}: {self.description}"

    def as_dict(self) -> dict:
        """The fields as a ``dict`` (``grid`` a ``dict`` too)."""
        return dataclasses.asdict(self)


def check(
    path: Optional[PathLike] = None,
    *,
    text: Optional[str] = None,
    name: Optional[str] = None,
    data: bool = False,
) -> Check:
    """Check a run file without running it, as ``roemer check`` does, and return a :class:`Check`.

    Parameters
    ----------
    path:
        The run file (``str`` or :class:`pathlib.Path`). :class:`FileNotFoundError` when there is no such file.
    text:
        The run file's text instead of a path; paths in it count from the working folder.
    name:
        The run's name (default: the file name without extension; ``"run"`` for ``text=``).
    data:
        Also set up the initial data, as ``roemer check --data`` does (solves the constraint equations: as long as
        the start of a run). By default only the layout is checked, so a file meant for a larger machine can be
        checked here.

    The file is read with the registry of the built-in pieces (boson and Proca stars, FUKA data, tabulated equations
    of state, ``[neutrinos]``) and those of the extensions built in. Raises :class:`RunFileError` with the parser's
    or the checks' message when the file is wrong, :class:`InitialDataError` when ``data=True`` and the initial
    data cannot be set up.
    """
    t, n, folder = _read_run_file(path, text, name, "check")
    with _errors():
        d = _core.check(t, n, folder, bool(data))
    g = d.pop("grid")
    grid = None if g is None else Grid(**{**g, "centre": tuple(g["centre"])})
    return Check(name=n, grid=grid, **d)


def run(
    path: Optional[PathLike] = None,
    *,
    out: PathLike = "results",
    device: Optional[str] = None,
    progress: Optional[Callable[[str], None]] = None,
    name: Optional[str] = None,
    text: Optional[str] = None,
) -> Path:
    """Run a run file, as ``roemer run`` does, and return the path of its HDF5 output.

    Parameters
    ----------
    path:
        The run file. :class:`FileNotFoundError` when there is no such file.
    out:
        The output folder: the results go to ``out/<name>.h5``, checkpoints to ``out/checkpoints/``. A run
        started again with the same settings and input files resumes from its checkpoint.
    device:
        ``None`` (the run file's ``[device] kind``; a GPU run falls back to the processor, with a progress
        line, when no GPU is present), ``"cpu"`` or ``"gpu"`` (:class:`DeviceError` without a GPU). The results
        are computationally equivalent on both.
    progress:
        Called with every progress line; by default the lines go to the logger ``"roemer"`` at
        level INFO. If it raises (or Ctrl-C is pressed), the run stops at its next progress line and the
        exception propagates; the run resumes from its last checkpoint when started again.
    name:
        The run's name (default: the file name without extension; ``"run"`` for ``text=``).
    text:
        The run file's text instead of a path; paths in it count from the working folder. In a loop over texts give
        each run a ``name`` of its own: when ``out/<name>.h5`` is the completed result of a run with other settings,
        nothing runs and :class:`OutputError` is raised.

    The run releases the GIL, so other Python threads keep running. Raises :class:`RunFileError` for a bad run
    file, :class:`DeviceError`, :class:`OutputError` when the output would replace another run's result (``text=``) or a
    file that the run reads, and when the run fails :class:`InitialDataError`, :class:`CheckpointError` or
    :class:`RunError` (all three are also :class:`RuntimeError`).
    """
    t, n, folder = _read_run_file(path, text, name, "run")
    if progress is None:
        progress = logger.info
    with _errors():
        return Path(_core.run(t, n, folder, str(out), device, progress, text is not None))


@dataclass(frozen=True)
class Results:
    """The output of one run (one HDF5 file), as returned by :func:`load`.

    Attributes
    ----------
    path:
        The file read.
    series:
        ``dict`` series name → ``dict`` column name → 1-D ``float64`` NumPy array (one value per sample; the
        first column is the time ``t``). One series per observer, e.g. ``constraints``, ``horizon``, ``waves``.
    attrs:
        ``dict`` of the file's string attributes: ``version``, ``git_commit``, ``run_file`` (the run file's
        text), ``result`` and others.
    """

    path: Path
    series: Dict[str, Dict[str, np.ndarray]] = field(repr=False)
    attrs: Dict[str, str] = field(repr=False)

    def __getitem__(self, name: str) -> Dict[str, np.ndarray]:
        """``res["horizon"]`` is ``res.series["horizon"]``."""
        return self.series[name]

    def __repr__(self) -> str:
        lines = [f"Results({str(self.path)!r})"]
        for k in ("version", "git_commit", "result"):
            if k in self.attrs:
                lines.append(f"  {k}: {self.attrs[k]}")
        for name, cols in self.series.items():
            n = len(next(iter(cols.values()))) if cols else 0
            shown = list(cols)
            more = ""
            if len(shown) > 8:
                more = f", … ({len(shown)} columns)"
                shown = shown[:8]
            lines.append(f"  {name}: {n} samples × [{', '.join(shown)}{more}]")
        return "\n".join(lines)


def _output_path(path) -> Path:
    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(2, "no such output file", str(p))
    return p


def load(path: PathLike) -> Results:
    """Read a run's HDF5 output (written by :func:`run` or ``roemer run``) into a :class:`Results`.

    :class:`FileNotFoundError` when there is no such file, :class:`OutputError` when it cannot be read.
    """
    p = _output_path(path)
    with _errors():
        attrs, series = _core.load(str(p))
    return Results(p, series, attrs)


@dataclass(frozen=True)
class Waves:
    """The waveform analysis of a ``waves`` observer, as returned by :func:`waves`.

    Per extraction radius: ``radii``, ``e_rad`` and ``j_z`` (radiated energy and z-angular momentum, NumPy
    arrays in the order of ``radii``), and ``e_rad_formula`` and ``j_z_formula``: the same at null infinity from that
    sphere alone, by the published formula at order 2. ``vectors`` names the angular vectors of the record's Ψ₄ (flat
    ones are corrected here); ``notes`` says in words what makes the numbers less certain, such as a run that ends in
    the middle of the wave. Extrapolated to null infinity (``None`` when there are not more radii than
    ``order``, or when they have too few retarded times in common): ``e_rad_inf``, ``j_z_inf``, the retarded time ``u`` and ``psi4`` / ``strain``: ``dict``
    ``(l, m)`` → complex NumPy array of R ψ₄,lm and R h_lm (h = h₊ − i h×) at the times ``u``.
    """

    radii: np.ndarray
    l_max: int
    modes: list = field(repr=False)
    omega0: float
    dt: float
    resampled: bool
    e_rad: np.ndarray
    j_z: np.ndarray
    vectors: str
    e_rad_formula: np.ndarray
    j_z_formula: np.ndarray
    notes: list = field(repr=False)
    order: int
    e_rad_inf: Optional[float] = None
    j_z_inf: Optional[float] = None
    u: Optional[np.ndarray] = field(default=None, repr=False)
    psi4: Optional[Dict[Tuple[int, int], np.ndarray]] = field(default=None, repr=False)
    strain: Optional[Dict[Tuple[int, int], np.ndarray]] = field(default=None, repr=False)


def waves(
    results: Union[Results, PathLike, None] = None,
    *,
    mass: Optional[float] = None,
    order: int = 2,
    series: str = "waves",
    omega0: Optional[float] = None,
) -> Waves:
    """Analyse the Ψ₄ modes of a ``waves`` observer, as ``roemer waves`` does (the same numbers).

    Parameters
    ----------
    results:
        A run's output: a :class:`Results` (from :func:`load`) or the path of its HDF5 file.
    mass:
        The total mass (for the areal radius and the retarded time).
    order:
        The polynomial order in 1/R of the extrapolation to infinity (needs more radii than ``order``).
    series:
        The series to read (``"waves"``; ``"waves_3"`` etc. when a run file has several ``waves`` observers).
    omega0:
        The cut-off frequency of the fixed-frequency integration; default a quarter of the (2,2) mode's mean
        frequency at the outermost radius (of the strongest mode's, when the (2,2) mode is below a tenth of it).

    The analysis reads the series from the file (``results.path`` for a :class:`Results`). Raises
    :class:`FileNotFoundError` when there is no such file, :class:`OutputError` when it cannot be read or has no
    such series, :class:`WaveformError` when the series cannot be analysed.
    """
    if results is None:
        raise TypeError("waves(): give a run's output (a Results or the path of its HDF5 file)")
    if mass is None:
        raise TypeError("waves(): the total mass is needed: waves(results, mass=...)")
    p = _output_path(results.path if isinstance(results, Results) else results)
    with _errors():
        d = _core.waves(str(p), float(mass), int(order), series, omega0)
    d["modes"] = [tuple(m) for m in d["modes"]]
    d["order"] = int(order)
    return Waves(**d)
