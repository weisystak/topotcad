"""topotcad: a small process-TCAD toolkit.

Level-set topography evolution (etch / deposition) implemented in C++ with a
Python front end. See the project README for the roadmap.
"""

from ._core import Grid2D, LevelSet, __version__, max_threads
from .plotting import plot_contour, plot_phi

__all__ = ["Grid2D", "LevelSet", "max_threads", "plot_contour", "plot_phi", "__version__"]
