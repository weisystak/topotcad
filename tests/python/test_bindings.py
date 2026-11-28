import math

import numpy as np
import pytest

import topotcad as tt
from conftest import unit_square


def test_version_and_threads():
    assert isinstance(tt.__version__, str) and tt.__version__
    assert tt.max_threads() >= 1


def test_grid_properties(grid):
    assert grid.shape == (201, 201)
    assert grid.dx == pytest.approx(0.01)
    assert grid.x()[0] == pytest.approx(-1.0)
    assert grid.x()[-1] == pytest.approx(1.0)
    X, Y = grid.meshgrid()
    assert X.shape == grid.shape
    assert X[0, 5] == pytest.approx(grid.x()[5])
    assert Y[7, 0] == pytest.approx(grid.y()[7])
    with pytest.raises(ValueError):
        tt.Grid2D(1, 10, 0.1)


def test_circle_area_and_perimeter(grid):
    ls = tt.LevelSet.circle(grid, 0.0, 0.0, 0.5)
    assert ls.area() == pytest.approx(math.pi * 0.25, rel=1e-3)
    assert ls.perimeter() == pytest.approx(math.pi, rel=1e-2)


def test_phi_is_a_writable_view(grid):
    ls = tt.LevelSet(grid)
    assert ls.area() == 0.0
    phi = ls.phi
    assert phi.shape == grid.shape
    X, Y = grid.meshgrid()
    phi[...] = np.hypot(X, Y) - 0.5  # write through the view
    assert ls.area() == pytest.approx(math.pi * 0.25, rel=1e-3)
    # the view stays valid after evolution (buffer is never reallocated)
    ls.advect(1.0, 0.1)
    assert phi[100, 180] == pytest.approx(0.3 - 0.1, abs=1e-10)


def test_phi_setter_checks_shape(grid):
    ls = tt.LevelSet(grid)
    with pytest.raises(ValueError):
        ls.phi = np.zeros((10, 10))
    ls.phi = -np.ones(grid.shape)
    assert ls.area() == pytest.approx(4.0)


def test_advect_accepts_scalar_and_array(grid):
    a = tt.LevelSet.circle(grid, 0.0, 0.0, 0.4)
    b = tt.LevelSet.circle(grid, 0.0, 0.0, 0.4)
    a.advect(1.0, 0.1)
    b.advect(np.ones(grid.shape), 0.1)
    np.testing.assert_allclose(a.phi, b.phi)
    with pytest.raises(ValueError):
        b.advect(np.ones((3, 3)), 0.1)


def test_deposit_and_etch(grid):
    ls = tt.LevelSet.circle(grid, 0.0, 0.0, 0.4)
    ls.deposit(rate=2.0, time=0.05)  # r -> 0.5
    assert ls.area() == pytest.approx(math.pi * 0.25, rel=2e-2)
    ls.etch(rate=1.0, time=0.2)  # r -> 0.3
    assert ls.area() == pytest.approx(math.pi * 0.09, rel=3e-2)


def test_csg_operators(grid):
    a = tt.LevelSet.circle(grid, -0.2, 0.0, 0.4)
    b = tt.LevelSet.circle(grid, 0.2, 0.0, 0.4)
    union, inter, diff = a | b, a & b, a - b
    assert union.area() + inter.area() == pytest.approx(2 * a.area(), abs=2e-3)
    assert diff.area() + inter.area() == pytest.approx(a.area(), abs=2e-3)
    assert a.area() == pytest.approx(math.pi * 0.16, rel=1e-3)  # operands untouched


def test_halfplane_substrate_touching_boundary():
    g = tt.Grid2D(101, 101, 0.01, 0.0, 0.0)
    sub = tt.LevelSet.halfplane(g, 0.0, 1.0, 0.0, 0.3)
    assert sub.area() == pytest.approx(0.3, abs=1e-12)
    assert sub.perimeter() == pytest.approx(1.0, abs=1e-12)


def test_reinitialize_restores_unit_gradient(grid):
    ls = tt.LevelSet.circle(grid, 0.05, -0.1, 0.4)
    ls.phi[...] *= 3.0
    ls.reinitialize()
    gy, gx = np.gradient(ls.phi, grid.dx)
    norm = np.hypot(gx, gy)
    X, Y = grid.meshgrid()
    ring = (np.hypot(X - 0.05, Y + 0.1) > 0.1) & (np.hypot(X - 0.05, Y + 0.1) < 0.8)
    assert np.abs(norm[ring] - 1.0).max() < 0.05  # measured ~0.03 at dx = 0.01, first order


def test_contour_shape_and_orientation(grid):
    ls = tt.LevelSet.circle(grid, 0.0, 0.0, 0.5)
    segs = ls.contour()
    assert segs.ndim == 3 and segs.shape[1:] == (2, 2)
    # every segment endpoint lies on the circle up to interpolation error
    r = np.hypot(segs[..., 0], segs[..., 1])
    assert np.abs(r - 0.5).max() < 1e-4
    # material on the left => counter-clockwise => positive shoelace sum
    a, b = segs[:, 0, :], segs[:, 1, :]
    shoelace = 0.5 * np.sum(a[:, 0] * b[:, 1] - b[:, 0] * a[:, 1])
    assert shoelace == pytest.approx(ls.area(), abs=1e-12)


def test_save_vtk(tmp_path, grid):
    path = tmp_path / "disc.vtk"
    tt.LevelSet.circle(grid, 0.0, 0.0, 0.5).save_vtk(str(path))
    head = path.read_text().splitlines()[:5]
    assert head[0] == "# vtk DataFile Version 3.0"
    assert head[3] == "DATASET STRUCTURED_POINTS"


def test_plotting_helpers_run_headless(grid):
    matplotlib = pytest.importorskip("matplotlib")
    matplotlib.use("Agg")
    ls = tt.LevelSet.circle(grid, 0.0, 0.0, 0.5)
    ax = tt.plot_contour(ls)
    assert ax is not None
    ax = tt.plot_phi(ls, levels=[-0.2, 0.2])
    assert ax is not None


def test_small_grid_smoke():
    g = unit_square(4)
    ls = tt.LevelSet.circle(g, 0.0, 0.0, 0.6)
    ls.advect(1.0, 0.1)
    ls.reinitialize()
    assert np.isfinite(ls.phi).all()
