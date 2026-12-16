"""Numerical relativity from Python.

The Python interface to Roemer, the numerical-relativity software (https://numericalsolution.com): check and run
format-2 run files, read their results as NumPy arrays, and analyse gravitational waveforms. The simulations
themselves run in the compiled Rust code, on the processor or on a GPU (CUDA or HIP), exactly as with the
``roemer`` program; the results are the same bit for bit.

Typical use::

    import numerical_relativity as nr

    print(nr.check("star.toml"))        # what the run file describes; ValueError if it is wrong
    h5 = nr.run("star.toml")            # results/star.h5 (resumable, progress through logging)
    res = nr.load(h5)
    res.series["fluid"]["rho_c"]        # a NumPy array
    w = nr.waves("binary.h5", mass=1.0) # radiated energy, modes and strain at infinity

Progress lines of :func:`run` go to the logger ``"numerical_relativity"`` (level INFO) unless a ``progress``
callable is given.
"""

from __future__ import annotations

import logging
import os
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Dict, Optional, Tuple, Union

import numpy as np

from . import _core

__all__ = ["check", "run", "load", "waves", "version", "extensions", "gpu_available", "Results", "Waves"]

__version__ = _core.version()

PathLike = Union[str, "os.PathLike[str]"]

logger = logging.getLogger("numerical_relativity")


def version() -> str:
    """The software's version, e.g. ``"0.5.0"``."""
    return _core.version()


def extensions() -> list:
    """The extensions built in, as a list of ``(name, description)`` pairs.

    Extensions read run files of other formats (for example the spacetime-pumping study's format 1); the
    Python module is built without them unless built with ``--features pump``. Format-2 run files need none.
    """
    return _core.extensions()


def gpu_available() -> bool:
    """True when a GPU (CUDA, or HIP in a HIP build) can be opened on this machine."""
    return _core.gpu_available()


def _read_run_file(path_or_text) -> Tuple[str, str]:
    """``(text, name)`` of a run file given as a path or as its text."""
    if isinstance(path_or_text, os.PathLike):
        p = Path(path_or_text)
        return p.read_text(), p.stem
    s = str(path_or_text)
    if "\n" in s:
        return s, "run"
    if Path(s).is_file():
        return Path(s).read_text(), Path(s).stem
    if "=" in s:
        return s, "run"
    raise FileNotFoundError(f"{s}: no such run file")


def check(path_or_text) -> str:
    """Check a run file without running it, as ``roemer check`` does.

    ``path_or_text`` is a path (``str`` or :class:`pathlib.Path`) or the run file's text (a string with a
    newline or an ``=``). Returns the description: levels, points, memory, time step, observers. Raises
    :class:`ValueError` with the parser's or the checks' message when the file is wrong.
    """
    text, name = _read_run_file(path_or_text)
    return _core.check(text, name)


def run(
    path: PathLike,
    out: PathLike = "results",
    device: Optional[str] = None,
    progress: Optional[Callable[[str], None]] = None,
    name: Optional[str] = None,
) -> Path:
    """Run a format-2 run file, as ``roemer run`` does, and return the path of its HDF5 output.

    Parameters
    ----------
    path:
        The run file (``format = 2``).
    out:
        The output folder: the results go to ``out/<name>.h5``, checkpoints to ``out/checkpoints/``. A run
        started again with the same run file resumes from its checkpoint.
    device:
        ``None`` (the run file's ``[evolution] device``; a GPU run falls back to the processor, with a progress
        line, when no GPU is present), ``"cpu"`` or ``"gpu"`` (an error without a GPU). The results are the
        same on both, bit for bit.
    progress:
        Called with every progress line; by default the lines go to the logger ``"numerical_relativity"`` at
        level INFO. If it raises (or Ctrl-C is pressed), the run stops at its next progress line and the
        exception propagates; the run resumes from its last checkpoint when started again.
    name:
        The run's name (default: the file name without extension).

    The run releases the GIL, so other Python threads keep running. Raises :class:`ValueError` for a bad run
    file and :class:`RuntimeError` when the run fails.
    """
    p = Path(path)
    text = p.read_text()
    if progress is None:
        progress = logger.info
    return Path(_core.run(text, name or p.stem, str(out), device, progress))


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


def load(path: PathLike) -> Results:
    """Read a run's HDF5 output (written by :func:`run` or ``roemer run``) into a :class:`Results`."""
    attrs, series = _core.load(str(path))
    return Results(Path(path), series, attrs)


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
    path: PathLike,
    mass: float,
    order: int = 2,
    series: str = "waves",
    omega0: Optional[float] = None,
) -> Waves:
    """Analyse the Ψ₄ modes of a ``waves`` observer, as ``roemer waves`` does (the same numbers).

    Parameters
    ----------
    path:
        A run's HDF5 output.
    mass:
        The total mass (for the areal radius and the retarded time).
    order:
        The polynomial order in 1/R of the extrapolation to infinity (needs more radii than ``order``).
    series:
        The series to read (``"waves"``; ``"waves_3"`` etc. when a run file has several ``waves`` observers).
    omega0:
        The cut-off frequency of the fixed-frequency integration; default a quarter of the (2,2) mode's mean
        frequency at the outermost radius.
    """
    d = _core.waves(str(path), float(mass), int(order), series, omega0)
    d["modes"] = [tuple(m) for m in d["modes"]]
    d["order"] = int(order)
    return Waves(**d)
