import pytest

import topotcad as tt


def unit_square(n: int, L: float = 2.0) -> tt.Grid2D:
    """Square [-L/2, L/2]^2 with n cells per side."""
    return tt.Grid2D(n + 1, n + 1, L / n, -L / 2, -L / 2)


@pytest.fixture
def grid():
    return unit_square(200)
