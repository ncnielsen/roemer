"""Numerical relativity from Python.

The Python interface to Roemer, the numerical-relativity software (https://numericalsolution.com): check and run
format-3 run files (format 2 too), read their results as NumPy arrays, and analyse gravitational waveforms. The simulations
themselves run in the compiled Rust code, on the processor or on a GPU (CUDA or HIP), exactly as with the
``roemer`` program; the results are the same bit for bit.

Typical use::

    import numerical_relativity as nr

    c = nr.check("star.toml")           # a Check: c.kind, c.grid, c.memory_gb, c.warnings; RunFileError if wrong
    h5 = nr.run("star.toml")            # results/star.h5 (resumable, progress through logging)
    res = nr.load(h5)
    res.series["fluid"]["rho_c"]        # a NumPy array
    w = nr.waves(res, mass=1.0)         # radiated energy, modes and strain at infinity

A run file is given as a path (``str`` or :class:`pathlib.Path`) or as its text with ``text=``. Progress lines of
:func:`run` go to the logger ``"numerical_relativity"`` (level INFO) unless a ``progress`` callable is given.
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
]

__version__ = _core.version()

PathLike = Union[str, "os.PathLike[str]"]

logger = logging.getLogger("numerical_relativity")


# --- errors ---------------------------------------------------------------------------------------------------------


class RoemerError(Exception):
    """The base of the errors the software raises (a missing file is :class:`FileNotFoundError` instead)."""


class RunFileError(RoemerError, ValueError):
    """A run file that cannot be read or fails its checks (a :class:`ValueError`, as before 0.10)."""


class DeviceError(RoemerError, ValueError):
    """A device that cannot be used: ``device="gpu"`` without a GPU, an unknown device, or a GPU stepper that cannot be
    made (memory, the driver)."""


class InitialDataError(RoemerError, RuntimeError):
    """Initial data that cannot be set up (a solver that does not converge, a data file that does not fit)."""


class CheckpointError(RoemerError, RuntimeError):
    """A checkpoint that cannot be resumed (another run file's, another system's) or written."""


class RunError(RoemerError, RuntimeError):
    """A run that failed while evolving (a :class:`RuntimeError`, as before 0.10)."""


class OutputError(RoemerError, ValueError):
    """A run's output (HDF5) that cannot be read, or a series it does not have."""


class WaveformError(RoemerError, ValueError):
    """A ``waves`` series that cannot be analysed."""


# The compiled core raises one exception, _core.CoreError(kind, message); the kind is that of the core's error
# (numerical_relativity::Error, one per variant: RunFile and Eos "run_file", InitialData, Checkpoint, Device, Output,
# Waveform, Extension "extensions"; Numerics and the rest "run"). Kinds without a class here raise RoemerError.
_ERRORS = {
    "run_file": RunFileError,
    "device": DeviceError,
    "initial_data": InitialDataError,
    "checkpoint": CheckpointError,
    "run": RunError,
    "output": OutputError,
    "waveform": WaveformError,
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
    """The software's version, e.g. ``"0.10.0"``."""
    return _core.version()


def extensions() -> list:
    """The extensions built in, as a list of ``(name, description)`` pairs.

    Extensions add pieces to format-3 run files or read run files of other formats (for example the
    spacetime-pumping study's format 1); the Python module is built without them unless built with ``--features
    pump`` (or ``light``). Boson and Proca stars, FUKA data, tabulated equations of state and ``[neutrinos]`` are
    built in and need none.
    """
    return _core.extensions()


def gpu_available() -> bool:
    """True when a GPU (CUDA, or HIP in a HIP build) can be opened on this machine."""
    return _core.gpu_available()


def _missing(p: Path) -> FileNotFoundError:
    return FileNotFoundError(2, "no such run file", str(p))


def _read_run_file(path, text: Optional[str], name: Optional[str], caller: str) -> Tuple[str, str]:
    """``(text, name)`` of a run file given as a path or with ``text=``.

    A string as the path that holds the text itself (a newline, or an ``=`` and no such file) is still read as the
    text, with a :class:`DeprecationWarning` (until 0.11).
    """
    if text is not None:
        if path is not None:
            raise TypeError(f"{caller}(): give the run file as a path or as text=, not both")
        return str(text), name or "run"
    if path is None:
        raise TypeError(f"{caller}(): give the run file as a path, or its text with text=")
    if isinstance(path, os.PathLike):
        p = Path(path)
        if not p.exists():
            raise _missing(p)
        return p.read_text(), name or p.stem
    s = str(path)
    if "\n" not in s and Path(s).is_file():
        return Path(s).read_text(), name or Path(s).stem
    if "\n" in s or "=" in s:
        warnings.warn(
            f"{caller}(): a run file's text as the first argument is deprecated (removed in 0.11); "
            f"use {caller}(text=...)",
            DeprecationWarning,
            stacklevel=3,
        )
        return s, name or "run"
    raise _missing(Path(s))


@dataclass(frozen=True)
class Grid:
    """The ``[grid]`` of a run file, as :func:`check` reports it.

    ``levels`` levels of ``points`` points per side, the coarsest with ``spacing``, the finest with
    ``finest_spacing``; ``centre``; ``periodic``; whether the refined boxes ``follow`` the punctures or stars, are
    ``adaptive``, or hold one box per puncture from level ``chains_from`` on.
    """

    levels: int
    points: int
    spacing: float
    finest_spacing: float
    centre: Tuple[float, float, float]
    periodic: bool
    follow: bool
    adaptive: bool
    chains_from: Optional[int]


@dataclass(frozen=True)
class Check:
    """What :func:`check` finds in a run file.

    Attributes
    ----------
    name:
        The run's name (the file name without extension, or ``name=``).
    format:
        ``"format 3"`` (``"format 2"`` for a file of that format), or the name of the extension that reads the file.
    kind:
        The initial data's ``kind`` (``"tov"``, ``"punctures"``, ``"boson_star"``, …; ``None`` for an extension's
        file).
    description:
        The description ``roemer check`` prints: levels, points, memory, time step, observers. ``str(check)`` is
        ``format + ": " + description`` (``"format 3: …"``), the string :func:`check` returned before 0.10.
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
    notes:
        The reader's notes (older key names read as the newer ones).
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
    notes: List[str] = field(default_factory=list)
    layout_checked: bool = False
    data_checked: bool = False

    def __str__(self) -> str:
        return f"{self.format}: {self.description}"

    def as_dict(self) -> dict:
        """The fields as a ``dict`` (``grid`` a ``dict`` too)."""
        return dataclasses.asdict(self)

    # Until 0.11: check() returned a str; its methods (startswith, splitlines, …) and `in` still work, with a warning.
    def __getattr__(self, attr: str):
        if attr.startswith("_") or not hasattr(str, attr):
            raise AttributeError(f"'Check' object has no attribute {attr!r}")
        warnings.warn(
            f"check() returns a Check since 0.10; use str(c).{attr} (the string form is removed in 0.11)",
            DeprecationWarning,
            stacklevel=2,
        )
        return getattr(str(self), attr)

    def __contains__(self, s: str) -> bool:
        warnings.warn("check() returns a Check since 0.10; use `... in str(c)`", DeprecationWarning, stacklevel=2)
        return s in str(self)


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
        The run file's text instead of a path.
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
    t, n = _read_run_file(path, text, name, "check")
    with _errors():
        d = _core.check(t, n, bool(data))
    g = d.pop("grid")
    grid = None if g is None else Grid(**{**g, "centre": tuple(g["centre"])})
    return Check(name=n, grid=grid, **d)


def run(
    path: Optional[PathLike] = None,
    out: PathLike = "results",
    device: Optional[str] = None,
    progress: Optional[Callable[[str], None]] = None,
    name: Optional[str] = None,
    *,
    text: Optional[str] = None,
) -> Path:
    """Run a run file (format 3, or format 2), as ``roemer run`` does, and return the path of its HDF5 output.

    Parameters
    ----------
    path:
        The run file (``format = 3``; ``format = 2`` is read as its upgrade). :class:`FileNotFoundError` when there is no such file.
    out:
        The output folder: the results go to ``out/<name>.h5``, checkpoints to ``out/checkpoints/``. A run
        started again with the same run file resumes from its checkpoint.
    device:
        ``None`` (the run file's ``[device] kind``; a GPU run falls back to the processor, with a progress
        line, when no GPU is present), ``"cpu"`` or ``"gpu"`` (:class:`DeviceError` without a GPU). The results
        are the same on both, bit for bit.
    progress:
        Called with every progress line; by default the lines go to the logger ``"numerical_relativity"`` at
        level INFO. If it raises (or Ctrl-C is pressed), the run stops at its next progress line and the
        exception propagates; the run resumes from its last checkpoint when started again.
    name:
        The run's name (default: the file name without extension; ``"run"`` for ``text=``).
    text:
        The run file's text instead of a path.

    The run releases the GIL, so other Python threads keep running. Raises :class:`RunFileError` for a bad run
    file, :class:`DeviceError`, and when the run fails :class:`InitialDataError`, :class:`CheckpointError` or
    :class:`RunError` (all three are :class:`RuntimeError`, as before 0.10).
    """
    t, n = _read_run_file(path, text, name, "run")
    if progress is None:
        progress = logger.info
    with _errors():
        return Path(_core.run(t, n, str(out), device, progress))


@dataclass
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


@dataclass
class Waves:
    """The waveform analysis of a ``waves`` observer, as returned by :func:`waves`.

    Per extraction radius: ``radii``, ``e_rad`` and ``j_z`` (radiated energy and z-angular momentum, NumPy
    arrays in the order of ``radii``). Extrapolated to null infinity (``None`` when there are not more radii than
    ``order``): ``e_rad_inf``, ``j_z_inf``, the retarded time ``u`` and ``psi4`` / ``strain``: ``dict``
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
    order: int
    e_rad_inf: Optional[float] = None
    j_z_inf: Optional[float] = None
    u: Optional[np.ndarray] = field(default=None, repr=False)
    psi4: Optional[Dict[Tuple[int, int], np.ndarray]] = field(default=None, repr=False)
    strain: Optional[Dict[Tuple[int, int], np.ndarray]] = field(default=None, repr=False)


def waves(
    results: Union[Results, PathLike, None] = None,
    mass: Optional[float] = None,
    order: int = 2,
    series: str = "waves",
    omega0: Optional[float] = None,
    *,
    path: Optional[PathLike] = None,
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
        frequency at the outermost radius.
    path:
        The keyword of the output's path before 0.10 (``waves(path=..., mass=...)``): deprecated, removed in 0.11.

    The analysis reads the series from the file (``results.path`` for a :class:`Results`). Raises
    :class:`FileNotFoundError` when there is no such file, :class:`OutputError` when it cannot be read or has no
    such series, :class:`WaveformError` when the series cannot be analysed.
    """
    if path is not None:
        if results is not None:
            raise TypeError("waves(): give the output as the first argument, not also path=")
        warnings.warn("waves(path=...) is deprecated (removed in 0.11); pass the path or a Results as the first argument", DeprecationWarning, stacklevel=2)
        results = path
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
