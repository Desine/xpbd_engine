#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include "env_base.hpp"
#include "human_env.hpp"

namespace py = pybind11;

PYBIND11_MODULE(xpbd_env, m)
{
    m.doc() = "XPBD Reinforcement Learning Environment bindings";

    using Env = xbpd_rl::HumanEnv;

    py::class_<Env>(m, "RLEnv")
        .def(py::init<>())
        .def("get_step_dt", &Env::get_step_dt)
        .def("set_env_step", &Env::set_env_step, py::arg("count"))
        .def("get_observation_dimension", &Env::get_observation_dimension)
        .def("get_action_dimension", &Env::get_action_dimension)
        .def("reset", &Env::reset)
        .def("step", &Env::step, py::arg("action"))
        .def("set_control_axes", &Env::set_control_axes, py::arg("axes"))
        .def("get_render_data", &Env::get_render_data);
}
