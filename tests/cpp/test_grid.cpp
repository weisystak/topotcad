#include <gtest/gtest.h>

#include <stdexcept>

#include "topotcad/grid.hpp"

using topotcad::Grid2D;

TEST(Grid2D, IndexingIsRowMajorWithXFastest) {
    const Grid2D g(5, 3, 0.5, -1.0, 2.0);
    EXPECT_EQ(g.size(), 15u);
    EXPECT_EQ(g.index(0, 0), 0u);
    EXPECT_EQ(g.index(4, 0), 4u);
    EXPECT_EQ(g.index(0, 1), 5u);
    EXPECT_EQ(g.index(4, 2), 14u);
}

TEST(Grid2D, NodeCoordinates) {
    const Grid2D g(5, 3, 0.5, -1.0, 2.0);
    EXPECT_DOUBLE_EQ(g.x(0), -1.0);
    EXPECT_DOUBLE_EQ(g.x(4), 1.0);
    EXPECT_DOUBLE_EQ(g.y(2), 3.0);
    EXPECT_DOUBLE_EQ(g.width(), 2.0);
    EXPECT_DOUBLE_EQ(g.height(), 1.0);
}

TEST(Grid2D, RejectsDegenerateInput) {
    EXPECT_THROW(Grid2D(1, 3, 0.5), std::invalid_argument);
    EXPECT_THROW(Grid2D(3, 3, 0.0), std::invalid_argument);
    EXPECT_THROW(Grid2D(3, 3, -1.0), std::invalid_argument);
}
