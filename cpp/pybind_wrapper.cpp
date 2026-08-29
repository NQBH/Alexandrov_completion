#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include "az_topology.hpp"

namespace py = pybind11;
using namespace az;

PYBIND11_MODULE(az_topology_py, m) {
    m.doc() = "AZ-Obstruction Topology Engine for Python/ML workflows";

    py::class_<CoveringSpace>(m, "CoveringSpace")
        .def(py::init<size_t>())
        .def("add_granule", &CoveringSpace::add_granule, "Add a geometric granule to the covering space");

    py::class_<CechStabilization>(m, "CechStabilization")
        .def_static("compute_gamma", &CechStabilization::compute_gamma, "Compute the transfinite stabilization ordinal");

    py::class_<SimplicialComplex>(m, "SimplicialComplex")
        .def_static("check_ppb", &SimplicialComplex::check_ppb, "Verify the Principal Posetic Basis precondition");

    py::class_<AlexandrovPoset>(m, "AlexandrovPoset")
        .def(py::init<const CoveringSpace&>());

    py::class_<IncidenceAlgebra>(m, "IncidenceAlgebra")
        .def(py::init<const AlexandrovPoset&>())
        .def("compute_az_obstruction", &IncidenceAlgebra::compute_az_obstruction, "Compute the AZ homological trace");
}
