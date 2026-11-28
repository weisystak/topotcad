#include "topotcad/advection.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "topotcad/omp.hpp"

namespace topotcad {

namespace {
inline double sq(double v) noexcept { return v * v; }
}  // namespace

void upwind_hamiltonian(const Grid2D& g, const std::vector<double>& phi,
                        const std::vector<double>& speed, std::vector<double>& out) {
    if (phi.size() != g.size() || speed.size() != g.size())
        throw std::invalid_argument("upwind_hamiltonian: field size does not match grid");
    out.resize(g.size());

    const int nx = g.nx;
    const int ny = g.ny;
    const double inv_dx = 1.0 / g.dx;

    TOPOTCAD_OMP_FOR
    for (int j = 0; j < ny; ++j) {
        for (int i = 0; i < nx; ++i) {
            const std::size_t k = g.index(i, j);
            const double p = phi[k];

            // Backward (m) and forward (p) differences; at the boundary the missing
            // one is replaced by the available one (zero-gradient extrapolation).
            const double dxm = (i > 0) ? (p - phi[k - 1]) * inv_dx : (phi[k + 1] - p) * inv_dx;
            const double dxp = (i < nx - 1) ? (phi[k + 1] - p) * inv_dx : dxm;
            const double dym = (j > 0) ? (p - phi[k - nx]) * inv_dx : (phi[k + nx] - p) * inv_dx;
            const double dyp = (j < ny - 1) ? (phi[k + nx] - p) * inv_dx : dym;

            const double v = speed[k];
            double grad2;
            if (v > 0.0) {
                // interface moves toward +grad phi: use D- where phi increases, D+ where it decreases
                grad2 = sq(std::max(dxm, 0.0)) + sq(std::min(dxp, 0.0)) +
                        sq(std::max(dym, 0.0)) + sq(std::min(dyp, 0.0));
            } else {
                grad2 = sq(std::max(dxp, 0.0)) + sq(std::min(dxm, 0.0)) +
                        sq(std::max(dyp, 0.0)) + sq(std::min(dym, 0.0));
            }
            out[k] = v * std::sqrt(grad2);
        }
    }
}

double stable_time_step(const Grid2D& g, const std::vector<double>& speed, double cfl) {
    if (!(cfl > 0.0)) throw std::invalid_argument("stable_time_step: cfl must be positive");
    double vmax = 0.0;
    for (double v : speed) vmax = std::max(vmax, std::abs(v));
    if (vmax == 0.0) return std::numeric_limits<double>::infinity();
    return cfl * g.dx / vmax;
}

int advect_level_set(const Grid2D& g, std::vector<double>& phi, const std::vector<double>& speed,
                     double time, double cfl, std::vector<double>& work) {
    if (time < 0.0) throw std::invalid_argument("advect_level_set: time must be non-negative");
    if (phi.size() != g.size() || speed.size() != g.size())
        throw std::invalid_argument("advect_level_set: field size does not match grid");
    if (time == 0.0) return 0;

    const double dt_max = stable_time_step(g, speed, cfl);
    if (!std::isfinite(dt_max)) return 0;  // zero speed everywhere: nothing moves

    const int nsteps = std::max(1, static_cast<int>(std::ceil(time / dt_max - 1e-12)));
    const double dt = time / nsteps;
    const std::size_t n = g.size();

    for (int step = 0; step < nsteps; ++step) {
        upwind_hamiltonian(g, phi, speed, work);
        TOPOTCAD_OMP_FOR
        for (long long k = 0; k < static_cast<long long>(n); ++k) {
            phi[static_cast<std::size_t>(k)] -= dt * work[static_cast<std::size_t>(k)];
        }
    }
    return nsteps;
}

}  // namespace topotcad
