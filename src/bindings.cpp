#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <algorithm>
#include <sstream>
#include <string>
#include <vector>

#include "topotcad/level_set.hpp"
#include "topotcad/omp.hpp"

#ifndef TOPOTCAD_VERSION
#define TOPOTCAD_VERSION "0.0.0"
#endif

namespace py = pybind11;
using namespace pybind11::literals;
using topotcad::Grid2D;
using topotcad::LevelSet;

namespace {

using FieldArray = py::array_t<double, py::array::c_style | py::array::forcecast>;

std::vector<double> to_field(const Grid2D& g, const FieldArray& arr, const char* what) {
    if (arr.ndim() != 2 || arr.shape(0) != g.ny || arr.shape(1) != g.nx) {
        std::ostringstream msg;
        msg << what << " must have shape (ny, nx) = (" << g.ny << ", " << g.nx << ")";
        throw py::value_error(msg.str());
    }
    return std::vector<double>(arr.data(), arr.data() + g.size());
}

}  // namespace

PYBIND11_MODULE(_core, m) {
    m.doc() = "topotcad core: level-set topography evolution on a 2D Cartesian grid";
    m.attr("__version__") = TOPOTCAD_VERSION;
    m.def("max_threads", &topotcad::max_threads, "Number of OpenMP threads available to the core (1 if built without OpenMP).");

    py::class_<Grid2D>(m, "Grid2D", R"doc(
Uniform Cartesian node grid. Node (i, j) sits at (x0 + i*dx, y0 + j*dx).
Fields on the grid are NumPy arrays of shape (ny, nx).)doc")
        .def(py::init<int, int, double, double, double>(), "nx"_a, "ny"_a, "dx"_a, "x0"_a = 0.0, "y0"_a = 0.0)
        .def_readonly("nx", &Grid2D::nx)
        .def_readonly("ny", &Grid2D::ny)
        .def_readonly("dx", &Grid2D::dx)
        .def_readonly("x0", &Grid2D::x0)
        .def_readonly("y0", &Grid2D::y0)
        .def_property_readonly("shape", [](const Grid2D& g) { return py::make_tuple(g.ny, g.nx); },
                               "Array shape (ny, nx) of fields on this grid.")
        .def_property_readonly("width", &Grid2D::width)
        .def_property_readonly("height", &Grid2D::height)
        .def("x", [](const Grid2D& g) {
            py::array_t<double> out(g.nx);
            auto r = out.mutable_unchecked<1>();
            for (int i = 0; i < g.nx; ++i) r(i) = g.x(i);
            return out;
        }, "Node x coordinates, shape (nx,).")
        .def("y", [](const Grid2D& g) {
            py::array_t<double> out(g.ny);
            auto r = out.mutable_unchecked<1>();
            for (int j = 0; j < g.ny; ++j) r(j) = g.y(j);
            return out;
        }, "Node y coordinates, shape (ny,).")
        .def("meshgrid", [](const Grid2D& g) {
            py::array_t<double> X({g.ny, g.nx}), Y({g.ny, g.nx});
            auto rx = X.mutable_unchecked<2>();
            auto ry = Y.mutable_unchecked<2>();
            for (int j = 0; j < g.ny; ++j)
                for (int i = 0; i < g.nx; ++i) {
                    rx(j, i) = g.x(i);
                    ry(j, i) = g.y(j);
                }
            return py::make_tuple(X, Y);
        }, "Node coordinate arrays (X, Y), each of shape (ny, nx).")
        .def("__eq__", [](const Grid2D& a, const Grid2D& b) { return a == b; })
        .def("__repr__", [](const Grid2D& g) {
            std::ostringstream s;
            s << "Grid2D(nx=" << g.nx << ", ny=" << g.ny << ", dx=" << g.dx << ", x0=" << g.x0 << ", y0=" << g.y0 << ")";
            return s.str();
        });

    py::class_<LevelSet>(m, "LevelSet", R"doc(
Implicit material region on a Grid2D.

Convention: phi < 0 inside the material, phi > 0 outside. A positive normal
speed grows the material (deposition); a negative one removes it (etching).)doc")
        .def(py::init<const Grid2D&>(), "grid"_a, "Empty domain (no material).")
        .def_static("circle", &LevelSet::circle, "grid"_a, "cx"_a, "cy"_a, "r"_a,
                    "Disc of radius r centred at (cx, cy).")
        .def_static("box", &LevelSet::box, "grid"_a, "xmin"_a, "ymin"_a, "xmax"_a, "ymax"_a,
                    "Axis-aligned rectangle.")
        .def_static("halfplane", &LevelSet::halfplane, "grid"_a, "nx"_a, "ny"_a, "px"_a, "py"_a,
                    "Half-plane: material where (nx, ny) . (p - (px, py)) < 0.")
        .def_property_readonly("grid", &LevelSet::grid, py::return_value_policy::reference_internal)
        .def_property(
            "phi",
            [](py::object self_obj) {
                auto& self = self_obj.cast<LevelSet&>();
                const Grid2D& g = self.grid();
                // Zero-copy view that keeps the LevelSet alive; writes go straight to the core.
                return py::array_t<double>({g.ny, g.nx},
                                           {static_cast<py::ssize_t>(sizeof(double)) * g.nx,
                                            static_cast<py::ssize_t>(sizeof(double))},
                                           self.phi().data(), self_obj);
            },
            [](LevelSet& self, const FieldArray& arr) {
                const auto v = to_field(self.grid(), arr, "phi");
                std::copy(v.begin(), v.end(), self.phi().begin());
            },
            "Level-set values, shape (ny, nx). The array is a writable view of the core buffer.")
        // CSG
        .def("unite", &LevelSet::unite, "other"_a, "In place: this = this | other.")
        .def("intersect", &LevelSet::intersect, "other"_a, "In place: this = this & other.")
        .def("subtract", &LevelSet::subtract, "other"_a, "In place: this = this - other.")
        .def("__or__", [](const LevelSet& a, const LevelSet& b) { LevelSet r(a); r.unite(b); return r; })
        .def("__and__", [](const LevelSet& a, const LevelSet& b) { LevelSet r(a); r.intersect(b); return r; })
        .def("__sub__", [](const LevelSet& a, const LevelSet& b) { LevelSet r(a); r.subtract(b); return r; })
        .def("copy", [](const LevelSet& a) { return LevelSet(a); })
        // evolution
        .def("advect", py::overload_cast<double, double, double>(&LevelSet::advect), "speed"_a, "time"_a,
             "cfl"_a = 0.5, "Move the interface with a uniform normal speed. Returns the number of sub-steps.")
        .def("advect",
             [](LevelSet& self, const FieldArray& speed, double time, double cfl) {
                 return self.advect(to_field(self.grid(), speed, "speed"), time, cfl);
             },
             "speed"_a, "time"_a, "cfl"_a = 0.5,
             "Move the interface with a node-wise normal speed array of shape (ny, nx).")
        .def("deposit", [](LevelSet& self, double rate, double time, double cfl) { return self.advect(rate, time, cfl); },
             "rate"_a, "time"_a, "cfl"_a = 0.5, "Isotropic deposition at the given rate (grows the material).")
        .def("etch", [](LevelSet& self, double rate, double time, double cfl) { return self.advect(-rate, time, cfl); },
             "rate"_a, "time"_a, "cfl"_a = 0.5, "Isotropic etch at the given rate (removes material).")
        .def("reinitialize", &LevelSet::reinitialize, "max_distance"_a = -1.0,
             "Rebuild phi as a signed distance function (Fast Marching). max_distance > 0 limits the band.")
        // geometry
        .def("contour", [](const LevelSet& self) {
            const auto segs = self.contour();
            py::array_t<double> out({static_cast<py::ssize_t>(segs.size()), py::ssize_t{2}, py::ssize_t{2}});
            auto r = out.mutable_unchecked<3>();
            for (py::ssize_t i = 0; i < static_cast<py::ssize_t>(segs.size()); ++i) {
                r(i, 0, 0) = segs[i].a.x;
                r(i, 0, 1) = segs[i].a.y;
                r(i, 1, 0) = segs[i].b.x;
                r(i, 1, 1) = segs[i].b.y;
            }
            return out;
        }, "Interface segments as an array of shape (N, 2, 2): [segment, endpoint, xy]. Material lies on the left.")
        .def("area", &LevelSet::area, "Area of the material region.")
        .def("perimeter", &LevelSet::perimeter, "Length of the interface inside the domain.")
        .def("save_vtk", &LevelSet::save_vtk, "path"_a, "Write phi as a legacy VTK file (ParaView).")
        .def("__repr__", [](const LevelSet& self) {
            std::ostringstream s;
            const Grid2D& g = self.grid();
            s << "LevelSet(grid=" << g.nx << "x" << g.ny << ", dx=" << g.dx << ", area=" << self.area() << ")";
            return s.str();
        });
}
