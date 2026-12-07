#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include "environment.hpp"

namespace py = pybind11;

PYBIND11_MODULE(xpbd_env, m) {
    py::class_<environment::WalkerEnv>(m, "WalkerEnv")
        .def(py::init<>())
        .def("get_observation_dimension", &environment::WalkerEnv::get_observation_dimension)
        .def("get_action_dimension", &environment::WalkerEnv::get_action_dimension)
        .def("reset", &environment::WalkerEnv::reset)
        .def("step", &environment::WalkerEnv::step)
        .def("set_target_velocity", [](environment::WalkerEnv& self, float vy) {
            self.set_target_velocity(vy);
        }, py::arg("vy"))
        .def("get_render_data", &environment::WalkerEnv::get_render_data);
}
