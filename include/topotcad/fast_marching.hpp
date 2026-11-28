#pragma once

#include <vector>

#include "topotcad/grid.hpp"

namespace topotcad {

/// Rebuild phi as a signed distance function (|grad phi| = 1) without moving its zero level set.
///
/// Nodes of cells cut by the interface are initialised with their exact distance
/// to the piecewise-linear (marching-squares) interface, then the Eikonal equation
/// |grad phi| = 1 is solved outward with the Fast Marching Method (O(N log N)).
///
/// @param max_distance  if > 0, march only inside a band of this width; nodes
///                      farther away are clamped to +-max_distance.
void reinitialize_fast_marching(const Grid2D& g, std::vector<double>& phi, double max_distance = -1.0);

}  // namespace topotcad
