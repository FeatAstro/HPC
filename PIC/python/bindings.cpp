// The Python module `pic`: the parts of the C++ code used by the tests.
// Arrays cross by copy, so `ions.x[0] = 1` changes nothing in C++: assign the whole array, `ions.x = array`.
#include <pybind11/functional.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include <vector>

#include <omp.h>

#include "field_solver.hpp"
#include "grid.hpp"
#include "initial_conditions.hpp"
#include "population.hpp"

namespace py = pybind11;

// forcecast: any numeric numpy array is converted to contiguous doubles
using DoubleArray = py::array_t<double, py::array::c_style | py::array::forcecast>;

static py::array_t<double> to_numpy(const std::vector<double>& values) {
    return py::array_t<double>(values.size(), values.data());
}

static std::vector<double> to_vector(const DoubleArray& array) {
    return std::vector<double>(array.data(), array.data() + array.size());
}

// Makes a std::vector<double> member readable and writable from Python as a numpy array.
#define ARRAY_PROPERTY(Class, member)                                                             \
    def_property(#member, [](const Class& object) { return to_numpy(object.member); },          \
                 [](Class& object, const DoubleArray& values) { object.member = to_vector(values); })

PYBIND11_MODULE(pic, m) {
    py::class_<Grid>(m, "Grid")
        .def(py::init([](int nx, double dx) { return Grid{nx, dx}; }), py::arg("nx"), py::arg("dx"))
        .def_readonly("nx", &Grid::nx)
        .def_readonly("dx", &Grid::dx)
        .def("length", &Grid::length);

    py::class_<VectorField>(m, "VectorField")
        .def(py::init<const Grid&>(), py::arg("grid"))
        .ARRAY_PROPERTY(VectorField, x)
        .ARRAY_PROPERTY(VectorField, y)
        .ARRAY_PROPERTY(VectorField, z);

    py::class_<Fields>(m, "Fields")
        .def(py::init([](const Grid& grid) { return Fields{VectorField(grid), VectorField(grid)}; }), py::arg("grid"))
        .def_readwrite("E", &Fields::E)
        .def_readwrite("B", &Fields::B);

    m.def("derivative_at_cell_centres", [](const DoubleArray& on_nodes, const Grid& grid) {
        return to_numpy(derivative_at_cell_centres(to_vector(on_nodes), grid));
    }, py::arg("on_nodes"), py::arg("grid"));
    m.def("derivative_at_nodes", [](const DoubleArray& on_cell_centres, const Grid& grid) {
        return to_numpy(derivative_at_nodes(to_vector(on_cell_centres), grid));
    }, py::arg("on_cell_centres"), py::arg("grid"));

    m.def("gather_on_nodes", [](const DoubleArray& on_nodes, double x, const Grid& grid) {
        return interpolate(to_vector(on_nodes), weights_on_nodes(x, grid));
    }, py::arg("on_nodes"), py::arg("x"), py::arg("grid"));
    m.def("gather_on_cell_centres", [](const DoubleArray& on_cell_centres, double x, const Grid& grid) {
        return interpolate(to_vector(on_cell_centres), weights_on_cell_centres(x, grid));
    }, py::arg("on_cell_centres"), py::arg("x"), py::arg("grid"));

    py::class_<Population>(m, "Population")
        .def(py::init([](double q, double m) { return Population{q, m}; }), py::arg("q") = 1.0, py::arg("m") = 1.0)
        .def_readwrite("q", &Population::q)
        .def_readwrite("m", &Population::m)
        .ARRAY_PROPERTY(Population, x)
        .ARRAY_PROPERTY(Population, vx)
        .ARRAY_PROPERTY(Population, vy)
        .ARRAY_PROPERTY(Population, vz)
        .ARRAY_PROPERTY(Population, w);

    py::class_<Moments>(m, "Moments")
        .def(py::init([](const Grid& grid) {
            return Moments{ScalarField(grid.nx, 0.0), VectorField(grid), ScalarField(grid.nx, 0.0)};
        }), py::arg("grid"))
        .ARRAY_PROPERTY(Moments, density)
        .def_readwrite("bulk_velocity", &Moments::bulk_velocity)
        .ARRAY_PROPERTY(Moments, temperature);

    m.def("maxwellian_protons", &maxwellian_protons, py::arg("grid"), py::arg("particles_per_cell"),
          py::arg("density"), py::arg("ux"), py::arg("uy"), py::arg("uz"), py::arg("temperature"), py::arg("seed"));
    m.def("push", &push, py::arg("ions"), py::arg("fields"), py::arg("grid"), py::arg("dt"));
    m.def("deposit", &deposit, py::arg("ions"), py::arg("grid"));

    m.def("set_number_of_threads", [](int n_threads) { omp_set_num_threads(n_threads); }, py::arg("n_threads"));

    // The cases are bound so that the tests read their parameters instead of copying them.
    py::class_<PlasmaParameters>(m, "PlasmaParameters")
        .def(py::init<>())
        .def_readonly("electron_temperature", &PlasmaParameters::electron_temperature)
        .def_readonly("resistivity", &PlasmaParameters::resistivity)
        .def_readonly("hyper_resistivity", &PlasmaParameters::hyper_resistivity);

    py::class_<Setup>(m, "Setup")
        .def_readonly("grid", &Setup::grid)
        .def_readonly("parameters", &Setup::parameters);

    m.def("ohm", &ohm, py::arg("moments"), py::arg("B"), py::arg("grid"), py::arg("parameters"));

    m.def("ion_sound_wave", &ion_sound_wave);
    m.def("resistive_decay", &resistive_decay);
}
