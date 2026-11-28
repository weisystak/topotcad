#pragma once

#include <vector>

#include "topotcad/grid.hpp"

namespace topotcad {

/// Upwind (Osher–Sethian / Engquist–Osher) approximation of H = V * |grad phi|.
///
/// For each node the one-sided differences are chosen according to the sign of
/// the normal speed V so that information flows in the direction of propagation.
/// At domain boundaries the missing one-sided difference is replaced by the
/// available one (zero-gradient extrapolation).
///
/// @param out  receives V*|grad phi| at every node (resized if needed)
void upwind_hamiltonian(const Grid2D& g, const std::vector<double>& phi,
                        const std::vector<double>& speed, std::vector<double>& out);

/// Largest forward-Euler step dt = cfl * dx / max|V|. Returns +inf if V == 0 everywhere.
/// For the 2D first-order scheme the step is stable for cfl <= 1/sqrt(2); 0.5 is a safe default.
double stable_time_step(const Grid2D& g, const std::vector<double>& speed, double cfl);

/// Integrate phi_t + V |grad phi| = 0 from t = 0 to t = time.
///
/// The interval is split into equal forward-Euler sub-steps no larger than
/// stable_time_step(). phi is updated in place (its storage is never reallocated).
/// @param work  scratch buffer, reused between calls
/// @return number of sub-steps taken
int advect_level_set(const Grid2D& g, std::vector<double>& phi, const std::vector<double>& speed,
                     double time, double cfl, std::vector<double>& work);

}  // namespace topotcad
