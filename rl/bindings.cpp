#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>
#include <cstring>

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
        // В env_base.hpp / bindings.cpp:
        // Вместо Action = std::vector<float> можно принимать py::array_t<float> в обертке:
        .def("step", [](Env &self, py::array_t<float, py::array::c_style | py::array::forcecast> action_arr)
             {
                auto buf = action_arr.request();
                const float *ptr = static_cast<const float *>(buf.ptr);
                
                auto [obs_vec, reward, terminated, truncated] = self.step_ptr(ptr, buf.size);

                py::array_t<float> out_obs(obs_vec.size());
                std::memcpy(out_obs.mutable_data(), obs_vec.data(), obs_vec.size() * sizeof(float));
                return py::make_tuple(out_obs, reward, terminated, truncated); })
        .def("set_control_axes", &Env::set_control_axes, py::arg("axes"))
        .def("get_render_data", &Env::get_render_data);
}
