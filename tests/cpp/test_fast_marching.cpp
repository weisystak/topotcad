#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <vector>

#include "topotcad/fast_marching.hpp"
#include "topotcad/level_set.hpp"

using topotcad::Grid2D;
using topotcad::LevelSet;

namespace {

Grid2D unit_square(int n) { return Grid2D(n + 1, n + 1, 2.0 / n, -1.0, -1.0); }

// Max |phi - exact distance| over nodes with |exact| <= band after reinitialising 3*phi_exact.
// band < 0 means "the seed layer only" (nodes within sqrt(2) dx of the interface).
double reinit_error(int n, double band) {
    const Grid2D g = unit_square(n);
    LevelSet ls = LevelSet::circle(g, 0.1, -0.05, 0.4);  // off-centre so nodes are generic
    const std::vector<double> exact = ls.phi();
    for (double& v : ls.phi()) v *= 3.0;  // destroy the distance property, keep the zero set
    ls.reinitialize();
    if (band < 0.0) band = std::sqrt(2.0) * g.dx;
    double err = 0.0;
    for (std::size_t k = 0; k < exact.size(); ++k)
        if (std::abs(exact[k]) <= band) err = std::max(err, std::abs(ls.phi()[k] - exact[k]));
    return err;
}

}  // namespace

TEST(FastMarching, RecoversDistanceFunctionNearInterface) {
    const double err = reinit_error(200, 0.3);  // dx = 0.01
    EXPECT_LT(err, 0.01);  // about one cell
}

TEST(FastMarching, MarchErrorIsFirstOrder) {
    const double coarse = reinit_error(100, 0.3);
    const double fine = reinit_error(200, 0.3);
    EXPECT_LT(fine, 0.75 * coarse);  // first-order scheme: roughly halves
}

TEST(FastMarching, GeometricSeedsAreSecondOrder) {
    const double coarse = reinit_error(100, -1.0);
    const double fine = reinit_error(200, -1.0);
    EXPECT_LT(coarse, 1e-3);
    EXPECT_LT(fine, 0.35 * coarse);  // distance to the linear interface: roughly quarters
}

TEST(FastMarching, ZeroLevelSetStaysInPlace) {
    const Grid2D g = unit_square(200);
    LevelSet ls = LevelSet::circle(g, 0.0, 0.0, 0.5);
    const double area_before = ls.area();
    for (double& v : ls.phi()) v *= 0.2;
    ls.reinitialize();
    EXPECT_NEAR(ls.area(), area_before, 1e-3 * area_before);
}

TEST(FastMarching, NarrowBandClampsFarField) {
    const Grid2D g = unit_square(100);
    LevelSet ls = LevelSet::circle(g, 0.0, 0.0, 0.3);
    ls.reinitialize(0.2);
    EXPECT_NEAR(ls(0, 0), 0.2, 1e-12);       // corner is far outside: clamped to +band
    EXPECT_NEAR(ls(50, 50), -0.2, 1e-12);    // centre is 0.3 inside: clamped to -band
    EXPECT_NEAR(ls(50, 70), 0.1, 2.0 * g.dx);  // (0, 0.4): 0.1 outside, inside the band
}

TEST(FastMarching, HandlesFieldWithoutInterface) {
    const Grid2D g = unit_square(20);
    LevelSet ls(g);  // everything positive
    ls.reinitialize();
    for (double v : ls.phi()) EXPECT_GT(v, 0.0);
}
