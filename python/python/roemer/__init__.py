"""Roemer from Python: the same module as ``numerical_relativity``, under the software's name.

``import roemer as nr`` and ``import numerical_relativity as nr`` give the same functions and classes.
"""

from numerical_relativity import *  # noqa: F401,F403
from numerical_relativity import __doc__ as _doc  # noqa: F401
import numerical_relativity as _nr

__all__ = getattr(_nr, "__all__", [n for n in dir(_nr) if not n.startswith("_")])
__version__ = getattr(_nr, "__version__", None)
