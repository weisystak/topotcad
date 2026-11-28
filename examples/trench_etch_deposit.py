"""Directional etch through a mask opening, then conformal liner deposition.

A first taste of the process-flow API. The etch uses a speed field that is
non-zero only below the mask opening, i.e. an ideal anisotropic (vertical) etch
with no lateral component; the liner is isotropic, which is why its corners
are rounded. Multi-material handling (mask as its own material, isotropic
undercut, flux-dependent rates) arrives in M2.

Writes examples/output/trench_*.vtk for ParaView and docs/figures/trench_etch_deposit.png.

    python examples/trench_etch_deposit.py
"""

from __future__ import annotations

import pathlib
import sys

import numpy as np

import topotcad as tt

HERE = pathlib.Path(__file__).resolve().parent
OUT = HERE / "output"


def main() -> int:
    OUT.mkdir(exist_ok=True)
    g = tt.Grid2D(201, 161, 1.0, 0.0, 0.0)  # 200 x 160 (nm), dx = 1 nm

    substrate = tt.LevelSet.halfplane(g, 0.0, 1.0, 0.0, 100.0)  # silicon below y = 100
    # Mask blocks overlap the substrate by one cell: coincident faces would leave a
    # zero-thickness seam of phi == 0 nodes in the union (see docs/numerics.md, §5).
    mask = tt.LevelSet.box(g, 0.0, 99.0, 70.0, 110.0) | tt.LevelSet.box(g, 130.0, 99.0, 200.0, 110.0)

    # Directional etch: the surface moves only where it is exposed through the opening.
    X, Y = g.meshgrid()
    exposed = (X > 70.0) & (X < 130.0)
    speed = np.where(exposed, -1.0, 0.0)  # nm per unit time, negative = etch

    wafer = substrate.copy()
    wafer.advect(speed, 40.0)
    wafer.reinitialize()
    wafer.save_vtk(str(OUT / "trench_after_etch.vtk"))
    etched = wafer.copy()

    # Conformal (isotropic) deposition of a 15 nm liner over wafer and mask.
    liner = wafer | mask
    liner.deposit(rate=1.0, time=15.0)
    liner.reinitialize()
    liner.save_vtk(str(OUT / "trench_after_liner.vtk"))

    print(f"substrate area {substrate.area():.1f}, after etch {etched.area():.1f}, "
          f"removed {substrate.area() - etched.area():.1f} nm^2 (nominal 60 x 40 = 2400)")
    print(f"liner deposited {liner.area() - (etched | mask).area():.1f} nm^2 over a "
          f"{(etched | mask).perimeter():.1f} nm surface (nominal 15 nm x surface)")

    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not installed; skipping figure", file=sys.stderr)
        return 0

    fig, ax = plt.subplots(figsize=(7, 5))
    tt.plot_contour(substrate, ax=ax, colors="0.7", linestyles="--", label="initial surface")
    tt.plot_contour(mask, ax=ax, colors="C3", label="mask")
    tt.plot_contour(etched, ax=ax, colors="C0", label="after directional etch")
    tt.plot_contour(liner, ax=ax, colors="C2", label="after 15 nm conformal liner")
    ax.set_xlabel("x (nm)")
    ax.set_ylabel("y (nm)")
    ax.set_title("directional etch through a mask, then conformal liner")
    ax.legend(loc="lower right", fontsize=8)
    fig.tight_layout()
    out = HERE.parent / "docs/figures/trench_etch_deposit.png"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=130)
    print(f"figure written to {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
