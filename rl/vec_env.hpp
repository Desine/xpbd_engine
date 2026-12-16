#pragma once
#include <pybind11/pybind11.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>
#include <cstring>
#include <memory>
#include <random>
#include <string>
#include <vector>
#include <omp.h>

namespace py = pybind11;

namespace xbpd_rl
{

template <typename EnvType>
class VecEnv
{
public:
    std::vector<std::unique_ptr<EnvType>> envs;
    size_t num_envs;
    size_t obs_dim;
    size_t act_dim;

    explicit VecEnv(size_t n_envs) : num_envs(n_envs)
    {
        envs.reserve(num_envs);
        std::random_device rd;

        for (size_t i = 0; i < num_envs; ++i)
        {
            auto env = std::make_unique<EnvType>();
            env->gen.seed(rd() + static_cast<unsigned int>(i * 1337));
            envs.push_back(std::move(env));
        }

        obs_dim = envs[0]->get_observation_dimension();
        act_dim = envs[0]->get_action_dimension();
    }

    py::array_t<float> reset()
    {
        py::array_t<float> out_obs({num_envs, obs_dim});
        float *obs_ptr = out_obs.mutable_data();

        {
            py::gil_scoped_release release;
            #pragma omp parallel for schedule(static)
            for (size_t i = 0; i < num_envs; ++i)
            {
                auto [obs_vec, reward, terminated, truncated] = envs[i]->reset();
                std::memcpy(obs_ptr + i * obs_dim, obs_vec.data(), obs_dim * sizeof(float));
            }
        }
        return out_obs;
    }

    py::tuple step(py::array_t<float, py::array::c_style | py::array::forcecast> actions)
    {
        auto buf = actions.request();
        const float *act_ptr = static_cast<const float *>(buf.ptr);

        py::array_t<float> out_obs({num_envs, obs_dim});
        py::array_t<float> out_rewards(num_envs);
        py::array_t<bool> out_terminated(num_envs);
        py::array_t<bool> out_truncated(num_envs);

        float *obs_ptr = out_obs.mutable_data();
        float *rew_ptr = out_rewards.mutable_data();
        bool *term_ptr = out_terminated.mutable_data();
        bool *trunc_ptr = out_truncated.mutable_data();

        {
            py::gil_scoped_release release;
            #pragma omp parallel for schedule(static)
            for (size_t i = 0; i < num_envs; ++i)
            {
                auto [obs_vec, reward, terminated, truncated] = envs[i]->step_ptr(act_ptr + i * act_dim, act_dim);

                if (terminated || truncated)
                {
                    auto [reset_obs_vec, r_rew, r_term, r_trunc] = envs[i]->reset();
                    std::memcpy(obs_ptr + i * obs_dim, reset_obs_vec.data(), obs_dim * sizeof(float));
                }
                else
                {
                    std::memcpy(obs_ptr + i * obs_dim, obs_vec.data(), obs_dim * sizeof(float));
                }

                rew_ptr[i] = reward;
                term_ptr[i] = terminated;
                trunc_ptr[i] = truncated;
            }
        }

        return py::make_tuple(out_obs, out_rewards, out_terminated, out_truncated);
    }

    void set_action_sum(size_t sum)
    {
        for (size_t i = 0; i < num_envs; ++i)
            envs[i]->set_action_sum(sum);
    }

    void set_control_axes(const typename EnvType::ControlAxes &axes)
    {
        for (size_t i = 0; i < num_envs; ++i)
            envs[i]->set_control_axes(axes);
    }

    size_t get_observation_dimension() const { return obs_dim; }
    size_t get_action_dimension() const { return act_dim; }
    size_t get_steps_per_action() const { return envs[0]->steps_per_action; }
    float get_action_dt() const { return envs[0]->get_action_dt(); }
    float get_world_dt() const { return envs[0]->get_world_dt(); }

    auto get_render_data(size_t env_idx = 0)
    {
        return envs[env_idx]->get_render_data();
    }
};

template <typename EnvType>
void bind_environment(py::module_ &m, const std::string &name)
{
    using VEnv = VecEnv<EnvType>;

    py::class_<EnvType>(m, name.c_str())
        .def(py::init<>())
        .def("get_action_dt", &EnvType::get_action_dt)
        .def("get_world_dt", &EnvType::get_world_dt)
        .def("set_action_sum", &EnvType::set_action_sum, py::arg("sum"))
        .def("get_observation_dimension", &EnvType::get_observation_dimension)
        .def("get_action_dimension", &EnvType::get_action_dimension)
        .def("reset", &EnvType::reset)
        .def("step", [](EnvType &self, py::array_t<float, py::array::c_style | py::array::forcecast> action_arr)
             {
                auto buf = action_arr.request();
                const float *ptr = static_cast<const float *>(buf.ptr);
                auto [obs_vec, reward, terminated, truncated] = self.step_ptr(ptr, buf.size);

                py::array_t<float> out_obs(obs_vec.size());
                std::memcpy(out_obs.mutable_data(), obs_vec.data(), obs_vec.size() * sizeof(float));
                return py::make_tuple(out_obs, reward, terminated, truncated); })
        .def("set_control_axes", &EnvType::set_control_axes, py::arg("axes"))
        .def("get_render_data", &EnvType::get_render_data);

    std::string vec_name = "Vec" + name;
    py::class_<VEnv>(m, vec_name.c_str())
        .def(py::init<size_t>(), py::arg("num_envs"))
        .def("reset", &VEnv::reset)
        .def("step", &VEnv::step)
        .def("set_action_sum", &VEnv::set_action_sum, py::arg("sum"))
        .def("set_control_axes", &VEnv::set_control_axes, py::arg("axes"))
        .def("get_observation_dimension", &VEnv::get_observation_dimension)
        .def("get_action_dimension", &VEnv::get_action_dimension)
        .def("get_steps_per_action", &VEnv::get_steps_per_action)
        .def("get_action_dt", &VEnv::get_action_dt)
        .def("get_world_dt", &VEnv::get_world_dt)
        .def("get_render_data", &VEnv::get_render_data, py::arg("env_idx") = 0);
}

} // namespace xbpd_rl
