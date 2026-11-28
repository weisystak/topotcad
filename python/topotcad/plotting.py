"""Matplotlib helpers (matplotlib is imported lazily so the core works without it)."""

from __future__ import annotations

import numpy as np


def plot_contour(ls, ax=None, **kwargs):
    """Draw the interface of a LevelSet as line segments.

    Extra keyword arguments go to ``matplotlib.collections.LineCollection``.
    Returns the axes.
    """
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection

    if ax is None:
        _, ax = plt.subplots()
    segs = ls.contour()
    kwargs.setdefault("linewidths", 1.5)
    ax.add_collection(LineCollection(segs, **kwargs))
    g = ls.grid
    ax.set_xlim(g.x0, g.x0 + g.width)
    ax.set_ylim(g.y0, g.y0 + g.height)
    ax.set_aspect("equal")
    return ax


def plot_phi(ls, ax=None, levels=None, **kwargs):
    """Show phi as an image with the zero level set drawn on top. Returns the axes."""
    import matplotlib.pyplot as plt

    if ax is None:
        _, ax = plt.subplots()
    g = ls.grid
    extent = (g.x0, g.x0 + g.width, g.y0, g.y0 + g.height)
    vmax = float(np.max(np.abs(ls.phi)))
    kwargs.setdefault("cmap", "RdBu")
    kwargs.setdefault("vmin", -vmax)
    kwargs.setdefault("vmax", vmax)
    im = ax.imshow(ls.phi, origin="lower", extent=extent, **kwargs)
    if levels:
        ax.contour(g.x(), g.y(), ls.phi, levels=levels, colors="k", linewidths=0.5)
    plot_contour(ls, ax=ax, colors="k")
    ax.figure.colorbar(im, ax=ax, label="phi")
    return ax
