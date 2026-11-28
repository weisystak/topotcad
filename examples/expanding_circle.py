"""Expanding-circle verification study.

Runs the uniform-speed advection on a sequence of grids, prints the error table
with the observed order of accuracy and writes docs/figures/expanding_circle.png.

    python examples/expanding_circle.py [--show]
"""

from __future__ import annotations

import argparse
import math
import pathlib
import sys

import numpy as np

import topotcad as tt

R0, SPEED, TIME = 0.3, 1.0, 0.2
SIZES = (25, 50, 100, 200, 400, 800)


def unit_square(n: int) -> tt.Grid2D:
    return tt.Grid2D(n + 1, n + 1, 2.0 / n, -1.0, -1.0)


def run(n: int):
    g = unit_square(n)
    ls = tt.LevelSet.circle(g, 0.0, 0.0, R0)
    steps = ls.advect(SPEED, TIME)
    r_exact = R0 + SPEED * TIME
    segs = ls.contour()
    radius_err = float(np.abs(np.hypot(segs[..., 0], segs[..., 1]) - r_exact).max())
    area_err = abs(ls.area() - math.pi * r_exact**2)
    return g.dx, steps, area_err, radius_err


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--show", action="store_true", help="open the figure in a window")
    parser.add_argument("--out", default=str(pathlib.Path(__file__).resolve().parents[1] / "docs/figures/expanding_circle.png"))
    args = parser.parse_args(argv)

    rows = [run(n) for n in SIZES]
    dx = np.array([r[0] for r in rows])
    area_err = np.array([r[2] for r in rows])
    radius_err = np.array([r[3] for r in rows])

    print(f"expanding circle: r0={R0}, V={SPEED}, T={TIME} -> r={R0 + SPEED * TIME}")
    print(f"{'n':>5} {'dx':>9} {'steps':>6} {'area err':>11} {'order':>6} {'radius err':>11} {'order':>6}")
    for k, (n, (h, steps, ea, er)) in enumerate(zip(SIZES, rows)):
        pa = math.log(area_err[k - 1] / ea) / math.log(dx[k - 1] / h) if k else float("nan")
        pr = math.log(radius_err[k - 1] / er) / math.log(dx[k - 1] / h) if k else float("nan")
        print(f"{n:>5} {h:>9.5f} {steps:>6} {ea:>11.3e} {pa:>6.2f} {er:>11.3e} {pr:>6.2f}")
    p_area = np.polyfit(np.log(dx), np.log(area_err), 1)[0]
    p_radius = np.polyfit(np.log(dx), np.log(radius_err), 1)[0]
    print(f"least-squares order: area {p_area:.2f}, radius {p_radius:.2f}")

    try:
        import matplotlib

        if not args.show:
            matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import matplotlib.ticker
    except ImportError:
        print("matplotlib not installed; skipping figure", file=sys.stderr)
        return 0

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4.2))

    # (a) interface snapshots on a coarse grid against the exact circles
    g = unit_square(100)
    ls = tt.LevelSet.circle(g, 0.0, 0.0, R0)
    theta = np.linspace(0, 2 * math.pi, 400)
    for k, t in enumerate(np.linspace(0, TIME, 5)):
        if k:
            ls.advect(SPEED, TIME / 4)
        r = R0 + SPEED * t
        ax1.plot(r * np.cos(theta), r * np.sin(theta), color="0.6", lw=3, alpha=0.6)
        tt.plot_contour(ls, ax=ax1, colors=f"C{k}", label=f"t = {t:.2f}" if k in (0, 4) else None)
    ax1.set_title(f"interface snapshots (n = 100, dx = {g.dx:.3g})")
    ax1.set_xlabel("x")
    ax1.set_ylabel("y")
    ax1.plot([], [], color="0.6", lw=3, alpha=0.6, label="exact")
    ax1.legend(loc="upper right", fontsize=8)

    # (b) convergence
    ax2.loglog(dx, area_err, "o-", label=f"area error (order {p_area:.2f})")
    ax2.loglog(dx, radius_err, "s-", label=f"max radius error (order {p_radius:.2f})")
    ax2.loglog(dx, radius_err[0] * dx / dx[0], "k--", lw=1, label="O(dx)")
    ax2.set_xlabel("dx")
    ax2.set_ylabel("error at t = T")
    ax2.set_title("grid convergence (first-order upwind + forward Euler)", fontsize=10)
    ax2.set_xticks(dx, [f"{h:g}" for h in dx], minor=False)
    ax2.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax2.grid(True, which="both", alpha=0.3)
    ax2.legend(fontsize=8)

    fig.tight_layout()
    out = pathlib.Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=130)
    print(f"figure written to {out}")
    if args.show:
        plt.show()
    return 0


if __name__ == "__main__":
    sys.exit(main())
