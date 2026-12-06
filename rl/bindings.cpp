#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include "environment.hpp"

namespace py = pybind11;

PYBIND11_MODULE(xpbd_env, m) {
    py::class_<environment::WalkerEnv>(m, "WalkerEnv")
        .def(py::init<>())
        .def("reset", &environment::WalkerEnv::reset)
        .def("step", &environment::WalkerEnv::step)
        .def("get_render_data", &environment::WalkerEnv::get_render_data);
}
