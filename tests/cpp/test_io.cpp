#include <gtest/gtest.h>

#include <cstdio>
#include <filesystem>
#include <fstream>
#include <string>

#include "topotcad/level_set.hpp"

using topotcad::Grid2D;
using topotcad::LevelSet;

TEST(Io, WritesLegacyVtkHeader) {
    const auto path = std::filesystem::temp_directory_path() / "topotcad_test_io.vtk";
    const Grid2D g(4, 3, 0.5, 1.0, 2.0);
    LevelSet::circle(g, 1.5, 2.5, 0.4).save_vtk(path.string());

    std::ifstream in(path);
    ASSERT_TRUE(in.is_open());
    std::string line;
    std::getline(in, line);
    EXPECT_EQ(line, "# vtk DataFile Version 3.0");
    std::getline(in, line);  // title
    std::getline(in, line);
    EXPECT_EQ(line, "ASCII");
    std::getline(in, line);
    EXPECT_EQ(line, "DATASET STRUCTURED_POINTS");
    std::getline(in, line);
    EXPECT_EQ(line, "DIMENSIONS 4 3 1");
    std::getline(in, line);
    EXPECT_EQ(line, "ORIGIN 1 2 0");
    std::getline(in, line);
    EXPECT_EQ(line, "SPACING 0.5 0.5 1");
    std::getline(in, line);
    EXPECT_EQ(line, "POINT_DATA 12");
    in.close();
    std::filesystem::remove(path);
}

TEST(Io, FailsOnUnwritablePath) {
    const Grid2D g(4, 3, 0.5);
    EXPECT_THROW(LevelSet(g).save_vtk("/nonexistent_dir_topotcad/x.vtk"), std::runtime_error);
}
