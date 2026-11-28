#include <gtest/gtest.h>

#include <cmath>

#include "topotcad/geometry.hpp"
#include "topotcad/level_set.hpp"

using topotcad::Grid2D;
using topotcad::LevelSet;
using topotcad::Segment;

namespace {
Grid2D unit_square(int n) { return Grid2D(n + 1, n + 1, 2.0 / n, -1.0, -1.0); }
constexpr double kPi = 3.14159265358979323846;

double shoelace(const std::vector<Segment>& segs) {
    double s = 0.0;
    for (const Segment& e : segs) s += e.a.x * e.b.y - e.b.x * e.a.y;
    return 0.5 * s;
}
}  // namespace

TEST(Geometry, CircleAreaIsSecondOrderAccurate) {
    const double exact = kPi * 0.25;
    const double e1 = std::abs(LevelSet::circle(unit_square(100), 0.0, 0.0, 0.5).area() - exact);
    const double e2 = std::abs(LevelSet::circle(unit_square(200), 0.0, 0.0, 0.5).area() - exact);
    EXPECT_LT(e2 / exact, 1e-3);
    EXPECT_LT(e2, 0.35 * e1);  // ~ 1/4 for a second-order method
}

TEST(Geometry, ClosedContourIsCounterClockwise) {
    const LevelSet ls = LevelSet::circle(unit_square(200), 0.0, 0.0, 0.5);
    const auto segs = ls.contour();
    EXPECT_FALSE(segs.empty());
    // Material on the left => counter-clockwise => positive shoelace area equal to area().
    EXPECT_NEAR(shoelace(segs), ls.area(), 1e-12);
    EXPECT_GT(shoelace(segs), 0.0);
}

// Linear interpolation cannot represent a sharp corner inside a cell: marching squares
// chamfers each corner by at most a triangle of area dx^2/2 and shortens the perimeter
// by at most (2 - sqrt 2) dx per corner. Straight edges themselves are reproduced exactly.
TEST(Geometry, BoxIsExactUpToCornerChamfer) {
    const Grid2D g(101, 101, 0.01, 0.0, 0.0);
    const double dx = g.dx;
    const LevelSet ls = LevelSet::box(g, 0.2, 0.3, 0.7, 0.9);
    EXPECT_NEAR(ls.area(), 0.5 * 0.6, 4 * 0.5 * dx * dx);
    EXPECT_NEAR(ls.perimeter(), 2.0 * (0.5 + 0.6), 4 * (2.0 - std::sqrt(2.0)) * dx);
    EXPECT_LE(ls.area(), 0.5 * 0.6 + 1e-12);  // chamfering can only remove material
}

TEST(Geometry, MaterialTouchingBoundaryIsClosedAlongIt) {
    const Grid2D g(101, 101, 0.01, 0.0, 0.0);
    const double dx = g.dx;
    // Rectangle hanging off the right and bottom edges: only two sides and one corner are interior.
    const LevelSet ls = LevelSet::box(g, 0.6, -0.5, 1.5, 0.4);
    EXPECT_NEAR(ls.area(), 0.4 * 0.4, 0.5 * dx * dx * 1.01);
    EXPECT_NEAR(ls.perimeter(), 0.4 + 0.4, (2.0 - std::sqrt(2.0)) * dx * 1.01);
}

TEST(Geometry, PointSegmentDistance) {
    const topotcad::Segment s{{0.0, 0.0}, {2.0, 0.0}};
    EXPECT_DOUBLE_EQ(topotcad::point_segment_distance({1.0, 1.0}, s), 1.0);   // interior projection
    EXPECT_DOUBLE_EQ(topotcad::point_segment_distance({3.0, 0.0}, s), 1.0);   // beyond endpoint b
    EXPECT_DOUBLE_EQ(topotcad::point_segment_distance({-3.0, 4.0}, s), 5.0);  // beyond endpoint a
    const topotcad::Segment degenerate{{1.0, 1.0}, {1.0, 1.0}};
    EXPECT_DOUBLE_EQ(topotcad::point_segment_distance({4.0, 5.0}, degenerate), 5.0);
}

TEST(Geometry, SaddleCellsAreResolvedConsistently) {
    // Two discs almost touching produce saddle configurations around the gap.
    const Grid2D g = unit_square(100);
    LevelSet ls = LevelSet::circle(g, -0.31, 0.0, 0.3);
    ls.unite(LevelSet::circle(g, 0.31, 0.0, 0.3));
    const double expected = 2.0 * kPi * 0.09;
    EXPECT_NEAR(ls.area(), expected, 5e-3 * expected);
    EXPECT_NEAR(shoelace(ls.contour()), ls.area(), 1e-12);
}

TEST(Geometry, EmptyAndFullDomains) {
    const Grid2D g = unit_square(20);
    const LevelSet empty(g);
    EXPECT_TRUE(empty.contour().empty());
    EXPECT_DOUBLE_EQ(empty.area(), 0.0);

    LevelSet full(g);
    for (double& v : full.phi()) v = -1.0;
    EXPECT_TRUE(full.contour().empty());
    EXPECT_NEAR(full.area(), 4.0, 1e-12);
}
