#pragma once

#include <cstddef>
#include <stdexcept>

namespace topotcad {

/// Uniform Cartesian grid of nodes in 2D.
///
/// Node (i, j) is located at (x0 + i*dx, y0 + j*dx). Fields are stored
/// row-major with i (x) varying fastest, i.e. index(i, j) = j*nx + i, which
/// maps directly onto a NumPy array of shape (ny, nx).
struct Grid2D {
    int nx;     ///< number of nodes along x
    int ny;     ///< number of nodes along y
    double dx;  ///< node spacing (identical along x and y)
    double x0;  ///< x coordinate of node i = 0
    double y0;  ///< y coordinate of node j = 0

    Grid2D(int nx_, int ny_, double dx_, double x0_ = 0.0, double y0_ = 0.0)
        : nx(nx_), ny(ny_), dx(dx_), x0(x0_), y0(y0_) {
        if (nx < 2 || ny < 2) throw std::invalid_argument("Grid2D: need at least 2 nodes per axis");
        if (!(dx > 0.0)) throw std::invalid_argument("Grid2D: dx must be positive");
    }

    std::size_t size() const noexcept {
        return static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny);
    }
    std::size_t index(int i, int j) const noexcept {
        return static_cast<std::size_t>(j) * static_cast<std::size_t>(nx) + static_cast<std::size_t>(i);
    }
    double x(int i) const noexcept { return x0 + i * dx; }
    double y(int j) const noexcept { return y0 + j * dx; }
    double width() const noexcept { return (nx - 1) * dx; }
    double height() const noexcept { return (ny - 1) * dx; }

    bool operator==(const Grid2D& o) const noexcept {
        return nx == o.nx && ny == o.ny && dx == o.dx && x0 == o.x0 && y0 == o.y0;
    }
    bool operator!=(const Grid2D& o) const noexcept { return !(*this == o); }
};

}  // namespace topotcad
