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
        .def("set_target_speed", [](environment::WalkerEnv& self, float speed) {
            self.set_target_speed(speed);
        }, py::arg("speed"))
        .def("set_target_height", [](environment::WalkerEnv& self, float height) {
            self.set_target_height(height);
        }, py::arg("height"))
        .def("get_render_data", &environment::WalkerEnv::get_render_data);
}
