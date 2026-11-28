#include <gtest/gtest.h>

#include <cmath>

#include "topotcad/level_set.hpp"

using topotcad::Grid2D;
using topotcad::LevelSet;

namespace {
// [-1, 1]^2 with n cells per side -> node spacing 2/n
Grid2D unit_square(int n) { return Grid2D(n + 1, n + 1, 2.0 / n, -1.0, -1.0); }
constexpr double kPi = 3.14159265358979323846;
}  // namespace

TEST(LevelSet, CircleIsSignedDistance) {
    const Grid2D g = unit_square(200);  // dx = 0.01
    const LevelSet ls = LevelSet::circle(g, 0.0, 0.0, 0.5);
    EXPECT_NEAR(ls(100, 100), -0.5, 1e-12);  // centre
    EXPECT_NEAR(ls(150, 100), 0.0, 1e-12);   // (0.5, 0) on the interface
    EXPECT_NEAR(ls(200, 100), 0.5, 1e-12);   // (1.0, 0)
}

TEST(LevelSet, BoxIsSignedDistance) {
    const Grid2D g = unit_square(200);
    const LevelSet ls = LevelSet::box(g, -0.5, -0.25, 0.5, 0.25);
    EXPECT_NEAR(ls(100, 100), -0.25, 1e-12);                   // centre: nearest edge is y = +-0.25
    EXPECT_NEAR(ls(150, 100), 0.0, 1e-12);                     // on the right edge
    EXPECT_NEAR(ls(200, 100), 0.5, 1e-12);                     // (1, 0): 0.5 right of the box
    EXPECT_NEAR(ls(200, 200), std::hypot(0.5, 0.75), 1e-12);   // corner distance
}

TEST(LevelSet, HalfplaneSubstrate) {
    const Grid2D g(101, 101, 0.01, 0.0, 0.0);
    const LevelSet ls = LevelSet::halfplane(g, 0.0, 1.0, 0.0, 0.3);  // material where y < 0.3
    EXPECT_LT(ls(50, 10), 0.0);
    EXPECT_GT(ls(50, 50), 0.0);
    EXPECT_NEAR(ls(50, 30), 0.0, 1e-12);
    EXPECT_NEAR(ls.area(), 0.3 * 1.0, 1e-12);  // exact: interface lies on grid nodes
}

TEST(LevelSet, CsgOperations) {
    const Grid2D g = unit_square(400);
    const LevelSet a = LevelSet::circle(g, -0.2, 0.0, 0.4);
    const LevelSet b = LevelSet::circle(g, 0.2, 0.0, 0.4);

    LevelSet u(a);
    u.unite(b);
    LevelSet i(a);
    i.intersect(b);
    LevelSet d(a);
    d.subtract(b);

    const double area_a = a.area();
    EXPECT_NEAR(area_a, kPi * 0.16, 2e-4);
    // inclusion-exclusion must hold exactly up to contour discretisation
    EXPECT_NEAR(u.area() + i.area(), 2.0 * area_a, 2e-3);
    EXPECT_NEAR(d.area() + i.area(), area_a, 2e-3);
    EXPECT_GT(i.area(), 0.0);
    EXPECT_LT(i.area(), area_a);
}

TEST(LevelSet, CsgRejectsMismatchedGrids) {
    const LevelSet a = LevelSet::circle(unit_square(10), 0, 0, 0.5);
    const LevelSet b = LevelSet::circle(unit_square(20), 0, 0, 0.5);
    LevelSet c(a);
    EXPECT_THROW(c.unite(b), std::invalid_argument);
}

TEST(LevelSet, PerimeterOfCircle) {
    const Grid2D g = unit_square(400);
    const LevelSet ls = LevelSet::circle(g, 0.0, 0.0, 0.5);
    EXPECT_NEAR(ls.perimeter(), 2.0 * kPi * 0.5, 0.01 * kPi);
}
