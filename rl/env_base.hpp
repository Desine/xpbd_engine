#pragma once
#include "xpbd/core/world.hpp"

#include <array>
#include <cstddef>
#include <cstdlib>
#include <print>
#include <random>
#include <tuple>
#include <utility>
#include <vector>

namespace xbpd_rl
{

template <typename ObsType>
class EnvBase
{
public:
    struct State
    {
        float reward = 0.0f;
        bool terminated = false;
        bool truncated = false;
    };

    using StateTuple = std::tuple<std::vector<float>, float, bool, bool>;
    using Action = std::vector<float>;

    xpbd::World world{};
    bool use_spatial_hashing = false;

    size_t action_dimension = 6;
    size_t episode_step = 0;
    size_t env_step = 0;
    size_t episode_count = 0;

    size_t steps_per_action = 2;
    size_t step_count_max = 600;
    size_t sampling_after_env_step = 0;

    std::mt19937 gen{std::random_device{}()};

    ObsType prev_obs{};
    Action curr_action;
    Action prev_action;

    std::vector<float> observation;

    virtual ~EnvBase() = default;

    virtual ObsType collect_observations() = 0;
    virtual std::vector<float> flatten_observations(const ObsType &obs) = 0;
    virtual float compute_reward(const ObsType &obs) = 0;
    virtual State evaluate_state(const ObsType &obs) = 0;
    virtual void apply_action(const Action &action) = 0;
    virtual void sample()
    {
    }
    using ControlAxes = std::array<float, 8>;

    virtual void set_control_axes(const ControlAxes &axes)
    {
    }

    size_t get_observation_dimension()
    {
        ObsType dummy{};
        return flatten_observations(dummy).size();
    }
    size_t get_action_dimension() const
    {
        return action_dimension;
    }

    bool sampling_allowed() const
    {
        return env_step >= sampling_after_env_step;
    }

    float seconds(size_t steps)
    {
        return steps / world.time_scale / world.tick_rate;
    }
    float steps(size_t seconds)
    {
        return seconds * world.time_scale * world.tick_rate;
    }

    StateTuple make_tuple(const State &state, const ObsType &obs)
    {
        return std::make_tuple(flatten_observations(obs), state.reward, state.terminated, state.truncated);
    }

    virtual StateTuple reset()
    {
        world.use_spatial_hashing = use_spatial_hashing;

        episode_step = 0;
        episode_count++;

        if (sampling_allowed())
            sample();

        curr_action.assign(action_dimension, 0.0f);
        prev_action.assign(action_dimension, 0.0f);

        prev_obs = collect_observations();
        ObsType current_obs = collect_observations();
        State state = evaluate_state(current_obs);
        prev_obs = current_obs;

        return make_tuple(state, current_obs);
    }

    StateTuple step_ptr(const float *action_ptr, size_t size)
    {
        if (size == action_dimension)
        {
            std::copy(action_ptr, action_ptr + size, curr_action.begin());
            apply_action(curr_action);
        }
        else
        {
            std::println("Error at EnvBase::step_ptr: action size != action_dimension");
        }

        for (size_t s = 0; s < steps_per_action; ++s)
        {
            episode_step++;
            env_step++;
            world.step();
        }

        ObsType current_obs = collect_observations();
        State state = evaluate_state(current_obs);
        StateTuple result = make_tuple(state, current_obs);
        prev_obs = current_obs;

        std::swap(prev_action, curr_action);
        return result;
    }

    float ramp_factor(size_t begin, size_t end) const
    {
        if (env_step <= begin) return 0.0f;
        if (env_step >= end) return 1.0f;
        return static_cast<float>(env_step - begin) / static_cast<float>(end - begin);
    };

    float get_step_dt() const
    {
        return static_cast<float>(steps_per_action) / (world.time_scale * world.tick_rate);
    }
    void set_env_step(size_t step)
    {
        env_step = step;
    }

    // Возвращает кортеж: (список координат точек [x, y], список отрезков [x1, y1, x2, y2])
    std::pair<std::vector<std::array<float, 2>>, std::vector<std::array<float, 4>>> get_render_data()
    {
        std::vector<std::array<float, 2>> points;
        std::vector<std::array<float, 4>> lines;

        for (size_t i = 0; i < world.scene.particle_storage.size(); ++i)
        {
            if (auto *p = world.scene.particle_storage.at(i))
                points.push_back({p->pos.x, p->pos.y});
        }

        for (size_t i = 0; i < world.scene.distance_constraint_storage.size(); ++i)
        {
            auto *dc = world.scene.distance_constraint_storage.at(i);
            if (!dc) continue;
            auto *p1 = world.scene.particle_storage.get(dc->id1);
            auto *p2 = world.scene.particle_storage.get(dc->id2);
            if (p1 && p2)
                lines.push_back({p1->pos.x, p1->pos.y, p2->pos.x, p2->pos.y});
        }

        for (size_t i = 0; i < world.scene.polygon_collider_storage.size(); ++i)
        {
            auto *pc = world.scene.polygon_collider_storage.at(i);
            if (!pc || pc->indices.size() < 2) continue;
            for (size_t j = 0; j < pc->indices.size(); ++j)
            {
                auto *p1 = world.scene.particle_storage.get(pc->indices[j]);
                auto *p2 = world.scene.particle_storage.get(pc->indices[(j + 1) % pc->indices.size()]);
                if (p1 && p2)
                    lines.push_back({p1->pos.x, p1->pos.y, p2->pos.x, p2->pos.y});
            }
        }

        return {points, lines};
    }
};

} // namespace xbpd_rl
