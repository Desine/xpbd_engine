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

    ObsType prev_obs{};
    Action curr_action;
    Action prev_action;
    Action prev_prev_action;

    size_t action_dimension = 6;
    size_t observation_dimension = 0;
    std::vector<float> observation = std::vector<float>(1024, 0.0f);

    xpbd::World world{};
    bool use_spatial_hashing = false;
    float dt_step = 0.0f;
    float dt_action = 0.0f;

    size_t step_count = 0;
    size_t action_count = 0;
    size_t action_sum = 0;
    size_t episode_count = 0;

    size_t steps_per_action = 5;
    float max_episode_duration_sec = 10.0f;

    std::mt19937 gen{std::random_device{}()};

    virtual ~EnvBase() = default;
    virtual ObsType collect_observations() = 0;
    virtual size_t flatten_observations(const ObsType &obs) = 0;
    virtual float compute_reward(const ObsType &obs) = 0;
    virtual State evaluate_state(const ObsType &obs) = 0;
    virtual void apply_action(const Action &action) = 0;
    virtual void sample()
    {
    }
    virtual void update_world()
    {
    }
    using ControlAxes = std::array<float, 8>;

    virtual void set_control_axes(const ControlAxes &axes)
    {
    }

    size_t get_observation_dimension()
    {
        if (observation_dimension == 0)
            reset();
        return observation_dimension;
    }
    size_t get_action_dimension() const
    {
        return action_dimension;
    }

    float world_steps_to_seconds(size_t world_steps) const
    {
        return world_steps * (world.time_scale / world.tick_rate);
    }

    size_t seconds_to_world_steps(float sec) const
    {
        return sec / (world.time_scale / world.tick_rate);
    }

    StateTuple make_tuple(const State &state, const ObsType &obs)
    {
        size_t dim = flatten_observations(obs);
        if (observation_dimension == 0)
        {
            observation_dimension = dim;
            observation.resize(observation_dimension);
        }

        return std::make_tuple(observation, state.reward, state.terminated, state.truncated);
    }

    virtual StateTuple reset()
    {
        episode_count++;

        dt_step = world.time_scale / world.tick_rate;
        dt_action = dt_step * steps_per_action;
        step_count = 0;
        action_count = 0;

        world.use_spatial_hashing = use_spatial_hashing;

        sample();

        curr_action.assign(action_dimension, 0.0f);
        prev_action.assign(action_dimension, 0.0f);
        prev_prev_action.assign(action_dimension, 0.0f);

        world.pecc.clear();

        ObsType current_obs = collect_observations();
        prev_obs = current_obs;

        State state{};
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
            step_count++;
            world.step();
            update_world();
        }
        action_count++;
        action_sum++;

        ObsType current_obs = collect_observations();
        State state = evaluate_state(current_obs);
        StateTuple result = make_tuple(state, current_obs);
        prev_obs = current_obs;

        prev_prev_action = std::move(prev_action);
        prev_action = curr_action;
        return result;
    }

    float ramp(size_t begin, size_t end) const
    {
        if (action_sum <= begin) return 0.0f;
        if (action_sum >= end) return 1.0f;
        return static_cast<float>(action_sum - begin) / static_cast<float>(end - begin);
    }

    float rev_ramp(size_t begin, size_t end) const
    {
        return 1.0f - ramp(begin, end);
    };

    float prob_0_1()
    {
        std::uniform_real_distribution<float> prob_0_1{0.0f, 1.0f};
        return prob_0_1(gen);
    }
    float prob_m1_1()
    {
        std::uniform_real_distribution<float> prob_m1_1{-1.0f, 1.0f};
        return prob_m1_1(gen);
    }

    float get_action_dt() const
    {
        return (world.time_scale / world.tick_rate) * steps_per_action;
    }
    float get_world_dt() const
    {
        return world.time_scale / world.tick_rate;
    }

    void set_action_sum(size_t sum)
    {
        action_sum = sum;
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
