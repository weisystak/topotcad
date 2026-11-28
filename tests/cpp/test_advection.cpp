#include <gtest/gtest.h>

#include <cmath>
#include <vector>

#include "topotcad/advection.hpp"
#include "topotcad/level_set.hpp"

using topotcad::Grid2D;
using topotcad::LevelSet;

namespace {
Grid2D unit_square(int n) { return Grid2D(n + 1, n + 1, 2.0 / n, -1.0, -1.0); }
constexpr double kPi = 3.14159265358979323846;
}  // namespace

TEST(Advection, UpwindGradientOfSignedDistanceIsOne) {
    // phi = |x - x0| is a distance function; away from the kink the scheme must return exactly 1.
    const Grid2D g = unit_square(100);
    std::vector<double> phi(g.size()), speed(g.size(), 1.0), out;
    for (int j = 0; j < g.ny; ++j)
        for (int i = 0; i < g.nx; ++i) phi[g.index(i, j)] = std::abs(g.x(i) - 0.3);
    topotcad::upwind_hamiltonian(g, phi, speed, out);
    EXPECT_NEAR(out[g.index(10, 50)], 1.0, 1e-12);
    EXPECT_NEAR(out[g.index(90, 50)], 1.0, 1e-12);
    EXPECT_NEAR(out[g.index(0, 0)], 1.0, 1e-12);  // boundary extrapolation keeps the slope
}

TEST(Advection, StableTimeStepScalesWithSpeed) {
    const Grid2D g = unit_square(100);
    std::vector<double> speed(g.size(), 4.0);
    EXPECT_DOUBLE_EQ(topotcad::stable_time_step(g, speed, 0.5), 0.5 * g.dx / 4.0);
    std::vector<double> zero(g.size(), 0.0);
    EXPECT_TRUE(std::isinf(topotcad::stable_time_step(g, zero, 0.5)));
}

TEST(Advection, UniformSpeedShiftsDistanceFunction) {
    // Exact solution of phi_t + V|grad phi| = 0 for a distance function: phi(x, t) = phi0(x) - V t.
    const Grid2D g = unit_square(200);
    LevelSet ls = LevelSet::circle(g, 0.0, 0.0, 0.5);
    const int steps = ls.advect(1.0, 0.1);
    EXPECT_GE(steps, 1);
    // Along the axes the upwind gradient is exact, so the value is exact up to round-off.
    EXPECT_NEAR(ls(180, 100), 0.3 - 0.1, 1e-10);  // (0.8, 0)
    EXPECT_NEAR(ls(100, 20), 0.3 - 0.1, 1e-10);   // (0, -0.8)
    // Off-axis the error is O(dx).
    EXPECT_NEAR(ls(160, 160), std::hypot(0.6, 0.6) - 0.5 - 0.1, 5.0 * g.dx);
}

TEST(Advection, DepositionGrowsAndEtchShrinks) {
    const Grid2D g = unit_square(200);
    LevelSet grow = LevelSet::circle(g, 0.0, 0.0, 0.4);
    grow.advect(+1.0, 0.1);  // r: 0.4 -> 0.5
    EXPECT_NEAR(grow.area(), kPi * 0.25, 0.02 * kPi * 0.25);

    LevelSet shrink = LevelSet::circle(g, 0.0, 0.0, 0.4);
    shrink.advect(-1.0, 0.1);  // r: 0.4 -> 0.3
    EXPECT_NEAR(shrink.area(), kPi * 0.09, 0.02 * kPi * 0.09);
}

TEST(Advection, SpatiallyVaryingSpeedOnlyMovesWhereNonZero) {
    const Grid2D g = unit_square(200);
    LevelSet ls = LevelSet::circle(g, 0.0, 0.0, 0.4);
    std::vector<double> speed(g.size(), 0.0);
    for (int j = 0; j < g.ny; ++j)
        for (int i = 0; i < g.nx; ++i)
            if (g.x(i) > 0.0) speed[g.index(i, j)] = 1.0;  // grow only in the right half-plane
    ls.advect(speed, 0.1);
    EXPECT_NEAR(ls(180, 100), 0.4 - 0.1, 1e-10);  // (0.8, 0) moved
    EXPECT_NEAR(ls(20, 100), 0.4, 1e-12);         // (-0.8, 0) untouched
}

TEST(Advection, ZeroTimeOrZeroSpeedIsNoOp) {
    const Grid2D g = unit_square(50);
    LevelSet ls = LevelSet::circle(g, 0.0, 0.0, 0.4);
    const std::vector<double> before = ls.phi();
    EXPECT_EQ(ls.advect(1.0, 0.0), 0);
    EXPECT_EQ(ls.advect(0.0, 1.0), 0);
    EXPECT_EQ(ls.phi(), before);
    EXPECT_THROW(ls.advect(1.0, -1.0), std::invalid_argument);
}
