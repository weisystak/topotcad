#include "topotcad/io.hpp"

#include <fstream>
#include <iomanip>
#include <stdexcept>

namespace topotcad {

void write_vtk(const std::string& path, const Grid2D& g, const std::vector<double>& field,
               const std::string& field_name) {
    if (field.size() != g.size()) throw std::invalid_argument("write_vtk: field size does not match grid");

    std::ofstream out(path);
    if (!out) throw std::runtime_error("write_vtk: cannot open '" + path + "' for writing");

    out << "# vtk DataFile Version 3.0\n"
        << "topotcad level set\n"
        << "ASCII\n"
        << "DATASET STRUCTURED_POINTS\n"
        << "DIMENSIONS " << g.nx << ' ' << g.ny << " 1\n"
        << std::setprecision(17) << "ORIGIN " << g.x0 << ' ' << g.y0 << " 0\n"
        << "SPACING " << g.dx << ' ' << g.dx << " 1\n"
        << "POINT_DATA " << g.size() << '\n'
        << "SCALARS " << field_name << " double 1\n"
        << "LOOKUP_TABLE default\n";

    out << std::setprecision(10);
    for (std::size_t k = 0; k < field.size(); ++k) {
        out << field[k] << ((k % 8 == 7) ? '\n' : ' ');
    }
    out << '\n';
    if (!out) throw std::runtime_error("write_vtk: error while writing '" + path + "'");
}

}  // namespace topotcad
