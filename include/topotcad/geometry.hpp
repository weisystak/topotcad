#pragma once

#include <vector>

#include "topotcad/grid.hpp"

namespace topotcad {

struct Point {
    double x;
    double y;
};

/// Oriented line segment. Walking from a to b, the material (phi < 0) is on the left.
struct Segment {
    Point a;
    Point b;
};

/// Zero level set of phi inside cell (i, j), whose lower-left node is (i, j).
///
/// Writes 0, 1 or 2 segments into `out` and returns how many. Segments are oriented
/// so the phi < 0 region is on their left, which makes closed contours
/// counter-clockwise. Saddle cells (cases 5 and 10) are disambiguated with the
/// cell-centre average.
int cell_segments(const Grid2D& g, const std::vector<double>& phi, int i, int j, Segment out[2]);

/// Extract the whole zero level set of phi as oriented segments (marching squares).
std::vector<Segment> marching_squares(const Grid2D& g, const std::vector<double>& phi);

/// Euclidean distance from a point to a segment (handles zero-length segments).
double point_segment_distance(Point p, const Segment& s) noexcept;

/// Area of the region {phi < 0}.
///
/// Uses the shoelace formula over the oriented marching-squares segments, closed
/// along the domain boundary where the material touches it. Second-order accurate.
double enclosed_area(const Grid2D& g, const std::vector<double>& phi);

/// Total length of the given segments.
double contour_length(const std::vector<Segment>& segments);

}  // namespace topotcad
