#pragma once

#include <string>
#include <vector>

#include "topotcad/grid.hpp"

namespace topotcad {

/// Write a scalar node field as a legacy ASCII VTK "STRUCTURED_POINTS" file (readable by ParaView).
void write_vtk(const std::string& path, const Grid2D& g, const std::vector<double>& field,
               const std::string& field_name = "phi");

}  // namespace topotcad
