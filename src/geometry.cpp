#include "topotcad/geometry.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace topotcad {

namespace {

// Zero crossing on the edge from pa (value fa) to pb (value fb); fa and fb have opposite signs.
inline Point crossing(Point pa, double fa, Point pb, double fb) noexcept {
    const double t = fa / (fa - fb);
    return {pa.x + t * (pb.x - pa.x), pa.y + t * (pb.y - pa.y)};
}

// Cell corners: c0 = (i, j), c1 = (i+1, j), c2 = (i+1, j+1), c3 = (i, j+1).
// Cell edges:   e0 = c0-c1 (bottom), e1 = c1-c2 (right), e2 = c3-c2 (top), e3 = c0-c3 (left).
// For every non-saddle case: the (from, to) edge pair of the single segment, oriented so
// that the material (phi < 0, bit set) lies on the left of the segment. -1 = no segment.
constexpr signed char kEdgeTable[16][2] = {
    {-1, -1},  // 0:  no material
    {0, 3},    // 1:  c0
    {1, 0},    // 2:  c1
    {1, 3},    // 3:  c0 c1
    {2, 1},    // 4:  c2
    {-1, -1},  // 5:  c0 c2      (saddle)
    {2, 0},    // 6:  c1 c2
    {2, 3},    // 7:  c0 c1 c2
    {3, 2},    // 8:  c3
    {0, 2},    // 9:  c0 c3
    {-1, -1},  // 10: c1 c3      (saddle)
    {1, 2},    // 11: c0 c1 c3
    {3, 1},    // 12: c2 c3
    {0, 1},    // 13: c0 c2 c3
    {3, 0},    // 14: c1 c2 c3
    {-1, -1},  // 15: full material
};

}  // namespace

int cell_segments(const Grid2D& g, const std::vector<double>& phi, int i, int j, Segment out[2]) {
    const double f0 = phi[g.index(i, j)];
    const double f1 = phi[g.index(i + 1, j)];
    const double f2 = phi[g.index(i + 1, j + 1)];
    const double f3 = phi[g.index(i, j + 1)];
    const int code = (f0 < 0.0 ? 1 : 0) | (f1 < 0.0 ? 2 : 0) | (f2 < 0.0 ? 4 : 0) | (f3 < 0.0 ? 8 : 0);
    if (code == 0 || code == 15) return 0;

    const Point c0{g.x(i), g.y(j)};
    const Point c1{g.x(i + 1), g.y(j)};
    const Point c2{g.x(i + 1), g.y(j + 1)};
    const Point c3{g.x(i), g.y(j + 1)};

    Point e[4] = {};
    if ((f0 < 0.0) != (f1 < 0.0)) e[0] = crossing(c0, f0, c1, f1);
    if ((f1 < 0.0) != (f2 < 0.0)) e[1] = crossing(c1, f1, c2, f2);
    if ((f3 < 0.0) != (f2 < 0.0)) e[2] = crossing(c3, f3, c2, f2);
    if ((f0 < 0.0) != (f3 < 0.0)) e[3] = crossing(c0, f0, c3, f3);

    if (code == 5 || code == 10) {
        // Saddle: decide the topology with the cell-centre value.
        const bool centre_inside = (f0 + f1 + f2 + f3) < 0.0;
        if (code == 5) {
            if (centre_inside) {  // c0 and c2 joined; cut off c1 and c3
                out[0] = {e[0], e[1]};
                out[1] = {e[2], e[3]};
            } else {  // c0 and c2 isolated
                out[0] = {e[0], e[3]};
                out[1] = {e[2], e[1]};
            }
        } else {
            if (centre_inside) {  // c1 and c3 joined; cut off c0 and c2
                out[0] = {e[3], e[0]};
                out[1] = {e[1], e[2]};
            } else {  // c1 and c3 isolated
                out[0] = {e[1], e[0]};
                out[1] = {e[3], e[2]};
            }
        }
        return 2;
    }
    out[0] = {e[kEdgeTable[code][0]], e[kEdgeTable[code][1]]};
    return 1;
}

std::vector<Segment> marching_squares(const Grid2D& g, const std::vector<double>& phi) {
    if (phi.size() != g.size()) throw std::invalid_argument("marching_squares: field size does not match grid");

    std::vector<Segment> segs;
    segs.reserve(static_cast<std::size_t>(2 * (g.nx + g.ny)));
    Segment cell[2];
    for (int j = 0; j < g.ny - 1; ++j)
        for (int i = 0; i < g.nx - 1; ++i) {
            const int n = cell_segments(g, phi, i, j, cell);
            for (int s = 0; s < n; ++s) segs.push_back(cell[s]);
        }
    return segs;
}

double point_segment_distance(Point p, const Segment& s) noexcept {
    const double vx = s.b.x - s.a.x, vy = s.b.y - s.a.y;
    const double wx = p.x - s.a.x, wy = p.y - s.a.y;
    const double len2 = vx * vx + vy * vy;
    double t = (len2 > 0.0) ? (wx * vx + wy * vy) / len2 : 0.0;
    t = std::min(1.0, std::max(0.0, t));
    return std::hypot(wx - t * vx, wy - t * vy);
}

double enclosed_area(const Grid2D& g, const std::vector<double>& phi) {
    double twice_area = 0.0;
    const auto add = [&](Point a, Point b) { twice_area += a.x * b.y - b.x * a.y; };

    for (const Segment& s : marching_squares(g, phi)) add(s.a, s.b);

    // Close the contour along the domain boundary, walking counter-clockwise, so the
    // shoelace sum also covers material that touches the boundary (e.g. a substrate).
    const auto walk = [&](int ia, int ja, int ib, int jb) {
        const std::size_t ka = g.index(ia, ja), kb = g.index(ib, jb);
        const Point pa{g.x(ia), g.y(ja)}, pb{g.x(ib), g.y(jb)};
        const bool in_a = phi[ka] < 0.0, in_b = phi[kb] < 0.0;
        if (in_a && in_b)
            add(pa, pb);
        else if (in_a)
            add(pa, crossing(pa, phi[ka], pb, phi[kb]));
        else if (in_b)
            add(crossing(pa, phi[ka], pb, phi[kb]), pb);
    };
    for (int i = 0; i < g.nx - 1; ++i) walk(i, 0, i + 1, 0);                    // bottom, +x
    for (int j = 0; j < g.ny - 1; ++j) walk(g.nx - 1, j, g.nx - 1, j + 1);      // right,  +y
    for (int i = g.nx - 1; i > 0; --i) walk(i, g.ny - 1, i - 1, g.ny - 1);      // top,    -x
    for (int j = g.ny - 1; j > 0; --j) walk(0, j, 0, j - 1);                    // left,   -y

    return 0.5 * twice_area;
}

double contour_length(const std::vector<Segment>& segments) {
    double len = 0.0;
    for (const Segment& s : segments) len += std::hypot(s.b.x - s.a.x, s.b.y - s.a.y);
    return len;
}

}  // namespace topotcad
