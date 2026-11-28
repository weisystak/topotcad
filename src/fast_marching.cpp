#include "topotcad/fast_marching.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <queue>
#include <stdexcept>
#include <utility>

#include "topotcad/geometry.hpp"

namespace topotcad {

namespace {

enum class State : unsigned char { Far, Trial, Known };

constexpr double kInf = std::numeric_limits<double>::infinity();

}  // namespace

void reinitialize_fast_marching(const Grid2D& g, std::vector<double>& phi, double max_distance) {
    const std::size_t n = g.size();
    if (phi.size() != n) throw std::invalid_argument("reinitialize_fast_marching: field size does not match grid");

    const int nx = g.nx;
    const int ny = g.ny;
    const double h = g.dx;

    std::vector<State> state(n, State::Far);
    std::vector<double> dist(n, kInf);
    std::vector<signed char> sign(n);
    for (std::size_t k = 0; k < n; ++k) sign[k] = (phi[k] < 0.0) ? -1 : 1;

    // ---- 1. Seed the band next to the interface geometrically ------------------------
    // Every node of a cell cut by the interface gets its exact distance to the
    // piecewise-linear interface (the marching-squares segments). Such a node is at
    // most sqrt(2)*h from the interface, so its nearest interface point lies in one of
    // the 4x4 cells around it; searching that block (not just the node's own cell)
    // keeps the seed exact when a neighbouring cell only touches the interface at a
    // corner. This is second-order accurate, unlike the classic one-axis crossing
    // estimate, and it reuses the contour extraction code.
    Segment segs[2];
    const auto seed_node = [&](int ci, int cj) {
        const std::size_t k = g.index(ci, cj);
        if (state[k] == State::Known) return;
        const Point p{g.x(ci), g.y(cj)};
        double best = kInf;
        for (int cj2 = std::max(0, cj - 2); cj2 <= std::min(ny - 2, cj + 1); ++cj2) {
            for (int ci2 = std::max(0, ci - 2); ci2 <= std::min(nx - 2, ci + 1); ++ci2) {
                const int ns = cell_segments(g, phi, ci2, cj2, segs);
                for (int s = 0; s < ns; ++s) best = std::min(best, point_segment_distance(p, segs[s]));
            }
        }
        dist[k] = best;
        state[k] = State::Known;
    };
    for (int j = 0; j < ny - 1; ++j) {
        for (int i = 0; i < nx - 1; ++i) {
            if (cell_segments(g, phi, i, j, segs) == 0) continue;
            seed_node(i, j);
            seed_node(i + 1, j);
            seed_node(i + 1, j + 1);
            seed_node(i, j + 1);
        }
    }
    // Nodes exactly on the interface that no segment touches (an isolated corner contact).
    for (std::size_t k = 0; k < n; ++k) {
        if (phi[k] == 0.0) {
            dist[k] = 0.0;
            state[k] = State::Known;
        }
    }

    // ---- 2. Fast marching outward from the band ---------------------------------------
    using Item = std::pair<double, std::size_t>;
    std::priority_queue<Item, std::vector<Item>, std::greater<Item>> heap;

    // Solve |grad d| = 1 at node k using its Known neighbours (upwind quadratic).
    const auto solve = [&](int i, int j, std::size_t k) -> double {
        double a = kInf, b = kInf;
        if (i > 0 && state[k - 1] == State::Known) a = std::min(a, dist[k - 1]);
        if (i < nx - 1 && state[k + 1] == State::Known) a = std::min(a, dist[k + 1]);
        if (j > 0 && state[k - nx] == State::Known) b = std::min(b, dist[k - nx]);
        if (j < ny - 1 && state[k + nx] == State::Known) b = std::min(b, dist[k + nx]);
        if (a < kInf && b < kInf && std::abs(a - b) < h)
            return 0.5 * (a + b + std::sqrt(2.0 * h * h - (a - b) * (a - b)));
        return std::min(a, b) + h;
    };

    const auto update = [&](int i, int j) {
        const std::size_t k = g.index(i, j);
        if (state[k] == State::Known) return;
        const double d = solve(i, j, k);
        if (d < dist[k]) {
            dist[k] = d;
            state[k] = State::Trial;
            heap.emplace(d, k);
        }
    };

    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            if (state[g.index(i, j)] != State::Known) continue;
            if (i > 0) update(i - 1, j);
            if (i < nx - 1) update(i + 1, j);
            if (j > 0) update(i, j - 1);
            if (j < ny - 1) update(i, j + 1);
        }
    }

    const double cap = (max_distance > 0.0) ? max_distance : kInf;
    while (!heap.empty()) {
        const auto [d, k] = heap.top();
        heap.pop();
        if (state[k] == State::Known || d > dist[k]) continue;  // stale heap entry
        if (d > cap) break;                                       // everything left is outside the band
        state[k] = State::Known;
        const int i = static_cast<int>(k % static_cast<std::size_t>(nx));
        const int j = static_cast<int>(k / static_cast<std::size_t>(nx));
        if (i > 0) update(i - 1, j);
        if (i < nx - 1) update(i + 1, j);
        if (j > 0) update(i, j - 1);
        if (j < ny - 1) update(i, j + 1);
    }

    // ---- 3. Write back with the original sign -----------------------------------------
    const double fallback = (cap < kInf) ? cap : std::hypot(g.width(), g.height());
    for (std::size_t k = 0; k < n; ++k) {
        double d = (state[k] == State::Known) ? dist[k] : fallback;
        d = std::min(d, cap);
        phi[k] = sign[k] * d;
    }
}

}  // namespace topotcad
