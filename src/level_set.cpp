#include "topotcad/level_set.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "topotcad/advection.hpp"
#include "topotcad/fast_marching.hpp"
#include "topotcad/io.hpp"
#include "topotcad/omp.hpp"

namespace topotcad {

LevelSet::LevelSet(const Grid2D& grid)
    : grid_(grid), phi_(grid.size(), std::hypot(grid.width(), grid.height())), work_() {}

LevelSet LevelSet::circle(const Grid2D& g, double cx, double cy, double r) {
    if (!(r > 0.0)) throw std::invalid_argument("LevelSet::circle: radius must be positive");
    LevelSet ls(g);
    for (int j = 0; j < g.ny; ++j)
        for (int i = 0; i < g.nx; ++i)
            ls(i, j) = std::hypot(g.x(i) - cx, g.y(j) - cy) - r;
    return ls;
}

LevelSet LevelSet::box(const Grid2D& g, double xmin, double ymin, double xmax, double ymax) {
    if (!(xmax > xmin) || !(ymax > ymin)) throw std::invalid_argument("LevelSet::box: empty box");
    const double cx = 0.5 * (xmin + xmax), cy = 0.5 * (ymin + ymax);
    const double hx = 0.5 * (xmax - xmin), hy = 0.5 * (ymax - ymin);
    LevelSet ls(g);
    for (int j = 0; j < g.ny; ++j) {
        for (int i = 0; i < g.nx; ++i) {
            // exact signed distance to an axis-aligned rectangle
            const double qx = std::abs(g.x(i) - cx) - hx;
            const double qy = std::abs(g.y(j) - cy) - hy;
            const double outside = std::hypot(std::max(qx, 0.0), std::max(qy, 0.0));
            const double inside = std::min(std::max(qx, qy), 0.0);
            ls(i, j) = outside + inside;
        }
    }
    return ls;
}

LevelSet LevelSet::halfplane(const Grid2D& g, double nx, double ny, double px, double py) {
    const double len = std::hypot(nx, ny);
    if (!(len > 0.0)) throw std::invalid_argument("LevelSet::halfplane: zero normal");
    nx /= len;
    ny /= len;
    LevelSet ls(g);
    for (int j = 0; j < g.ny; ++j)
        for (int i = 0; i < g.nx; ++i)
            ls(i, j) = nx * (g.x(i) - px) + ny * (g.y(j) - py);
    return ls;
}

void LevelSet::require_same_grid(const LevelSet& other) const {
    if (grid_ != other.grid_) throw std::invalid_argument("LevelSet: operands live on different grids");
}

void LevelSet::unite(const LevelSet& other) {
    require_same_grid(other);
    for (std::size_t k = 0; k < phi_.size(); ++k) phi_[k] = std::min(phi_[k], other.phi_[k]);
}

void LevelSet::intersect(const LevelSet& other) {
    require_same_grid(other);
    for (std::size_t k = 0; k < phi_.size(); ++k) phi_[k] = std::max(phi_[k], other.phi_[k]);
}

void LevelSet::subtract(const LevelSet& other) {
    require_same_grid(other);
    for (std::size_t k = 0; k < phi_.size(); ++k) phi_[k] = std::max(phi_[k], -other.phi_[k]);
}

int LevelSet::advect(const std::vector<double>& speed, double time, double cfl) {
    if (speed.size() != grid_.size()) throw std::invalid_argument("LevelSet::advect: speed size does not match grid");
    return advect_level_set(grid_, phi_, speed, time, cfl, work_);
}

int LevelSet::advect(double speed, double time, double cfl) {
    const std::vector<double> field(grid_.size(), speed);
    return advect_level_set(grid_, phi_, field, time, cfl, work_);
}

void LevelSet::reinitialize(double max_distance) { reinitialize_fast_marching(grid_, phi_, max_distance); }

std::vector<Segment> LevelSet::contour() const { return marching_squares(grid_, phi_); }

double LevelSet::area() const { return enclosed_area(grid_, phi_); }

double LevelSet::perimeter() const { return contour_length(contour()); }

void LevelSet::save_vtk(const std::string& path) const { write_vtk(path, grid_, phi_, "phi"); }

}  // namespace topotcad
