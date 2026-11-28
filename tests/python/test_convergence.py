"""Verification: an expanding circle under uniform normal speed.

For phi_t + V |grad phi| = 0 with V = const and a circular initial interface of
radius r0, the exact interface at time t is a circle of radius r0 + V t.
The first-order upwind scheme with forward Euler must converge with order ~1 in dx.
"""

import math

import numpy as np
import pytest

import topotcad as tt
from conftest import unit_square

R0, SPEED, TIME = 0.3, 1.0, 0.2
R_EXACT = R0 + SPEED * TIME


def expanding_circle_errors(n: int):
    """Return (dx, area_error, max_radius_error) for n cells per side."""
    g = unit_square(n)
    ls = tt.LevelSet.circle(g, 0.0, 0.0, R0)
    ls.advect(SPEED, TIME)
    area_err = abs(ls.area() - math.pi * R_EXACT**2)
    segs = ls.contour()
    radius_err = float(np.abs(np.hypot(segs[..., 0], segs[..., 1]) - R_EXACT).max())
    return g.dx, area_err, radius_err


def observed_order(dx, err):
    """Least-squares slope of log(err) vs log(dx)."""
    return float(np.polyfit(np.log(dx), np.log(err), 1)[0])


@pytest.mark.parametrize("sizes", [(50, 100, 200, 400)])
def test_expanding_circle_converges_first_order(sizes):
    rows = [expanding_circle_errors(n) for n in sizes]
    dx = np.array([r[0] for r in rows])
    area_err = np.array([r[1] for r in rows])
    radius_err = np.array([r[2] for r in rows])

    assert np.all(np.diff(area_err) < 0), f"area error must decrease: {area_err}"
    assert np.all(np.diff(radius_err) < 0), f"radius error must decrease: {radius_err}"

    p_area = observed_order(dx, area_err)
    p_radius = observed_order(dx, radius_err)
    assert p_area > 0.85, f"area error order {p_area:.2f} is below first order"
    assert p_radius > 0.85, f"radius error order {p_radius:.2f} is below first order"
    # On the finest grid the interface must be within a couple of cells of the exact circle.
    assert radius_err[-1] < 2 * dx[-1]


def test_reinitialization_does_not_move_interface():
    g = unit_square(200)
    ls = tt.LevelSet.circle(g, 0.0, 0.0, R0)
    ls.advect(SPEED, TIME)
    area_before = ls.area()
    ls.reinitialize()
    assert ls.area() == pytest.approx(area_before, rel=1e-3)
