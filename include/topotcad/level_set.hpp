#pragma once

#include <string>
#include <vector>

#include "topotcad/geometry.hpp"
#include "topotcad/grid.hpp"

namespace topotcad {

/// Implicit description of a material region on a Grid2D.
///
/// Sign convention: phi < 0 inside the material, phi > 0 outside, phi == 0 on the
/// interface. A positive normal speed moves the interface outward (deposition),
/// a negative one moves it inward (etching).
///
/// phi is never reallocated after construction, so external views of the buffer
/// (e.g. a NumPy array sharing the memory) stay valid across advect/reinitialize.
class LevelSet {
public:
    /// Empty domain (no material): phi is set to the domain diagonal everywhere.
    explicit LevelSet(const Grid2D& grid);

    /// Disc of radius r centred at (cx, cy); phi is the exact signed distance.
    static LevelSet circle(const Grid2D& g, double cx, double cy, double r);
    /// Axis-aligned rectangle [xmin, xmax] x [ymin, ymax]; phi is the exact signed distance.
    static LevelSet box(const Grid2D& g, double xmin, double ymin, double xmax, double ymax);
    /// Half-plane: material where n . (p - p0) < 0, with n = (nx, ny) and p0 = (px, py).
    /// e.g. halfplane(g, 0, 1, 0, h) is a substrate filling y < h.
    static LevelSet halfplane(const Grid2D& g, double nx, double ny, double px, double py);

    const Grid2D& grid() const noexcept { return grid_; }
    std::vector<double>& phi() noexcept { return phi_; }
    const std::vector<double>& phi() const noexcept { return phi_; }
    double& operator()(int i, int j) { return phi_[grid_.index(i, j)]; }
    double operator()(int i, int j) const { return phi_[grid_.index(i, j)]; }

    // --- constructive solid geometry (in place) ---------------------------------------
    void unite(const LevelSet& other);      ///< this = this U other      (min)
    void intersect(const LevelSet& other);  ///< this = this ^ other      (max)
    void subtract(const LevelSet& other);   ///< this = this \ other      (max(a, -b))

    // --- evolution ----------------------------------------------------------------------
    /// Move the interface with a node-wise normal speed for the given duration. Returns #steps.
    int advect(const std::vector<double>& speed, double time, double cfl = 0.5);
    /// Move the interface with a uniform normal speed for the given duration. Returns #steps.
    int advect(double speed, double time, double cfl = 0.5);
    /// Restore the signed-distance property with the Fast Marching Method.
    void reinitialize(double max_distance = -1.0);

    // --- geometry queries ---------------------------------------------------------------
    std::vector<Segment> contour() const;  ///< oriented interface segments (marching squares)
    double area() const;                   ///< area of the material region
    double perimeter() const;              ///< length of the interface inside the domain

    /// Write phi to a legacy VTK file.
    void save_vtk(const std::string& path) const;

private:
    Grid2D grid_;
    std::vector<double> phi_;
    std::vector<double> work_;

    void require_same_grid(const LevelSet& other) const;
};

}  // namespace topotcad
