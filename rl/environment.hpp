#pragma once
#include "xpbd/core/actuators.hpp"
#include "xpbd/core/entity.hpp"
#include "xpbd/core/storage/handles.hpp"
#include "xpbd/core/world.hpp"

#include <cstddef>
#include <cstdlib>
#include <random>
#include <vector>
#include <tuple>

namespace environment
{
class WalkerEnv
{
public:
    struct State
    {
        float vel_x = 0.0f;
        float vel_y = 0.0f;
        float angle_spine = 0.0f;
        float angle_pelvis1 = 0.0f;
        float angle_pelvis2 = 0.0f;
        float angle_knee1 = 0.0f;
        float angle_knee2 = 0.0f;
        float angle_toes1 = 0.0f;
        float angle_toes2 = 0.0f;
        bool touching1 = false;
        bool touching2 = false;

        float reward = 0.0f;
        bool terminated = false;
        bool truncated = false;
    };

    using StateObservations = std::vector<float>;
    using StateTuple = std::tuple<std::vector<float>, float, bool, bool>;
    using Action = std::vector<float>;
    const size_t action_dimension = 6;
    /*
    float angle_pelvis1;
    float angle_pelvis2;
    float angle_knee1;
    float angle_knee2;
    float angle_toes1;
    float angle_toes2;
    */

    xpbd::World world{};
    float drag = 1.0f;
    size_t steps_per_action = 5;

    size_t step_count = 0;
    size_t step_count_max = 2000;

    size_t total_env_steps = 0;
    size_t curriculum_start_step = 0; // 500'000

    std::mt19937 gen{std::random_device{}()};

    State prev_state{};
    Action curr_action = std::vector<float>(action_dimension, 0.0f);
    Action prev_action = std::vector<float>(action_dimension, 0.0f);

    xpbd::EntityId entity_id;

    xpbd::ParticleId pelvis_id, shoulder_id;
    xpbd::ParticleId knee1_id, knee2_id;
    xpbd::ParticleId ancle1_id, ancle2_id;
    xpbd::ParticleId toes1_id, toes2_id;

    xpbd::AngularServoId servo_pelvis1_id, servo_pelvis2_id;
    xpbd::AngularServoId servo_knee1_id, servo_knee2_id;
    xpbd::AngularServoId servo_toes1_id, servo_toes2_id;

    xpbd::AngleConstraintId angle_pelvis1_id, angle_pelvis2_id;
    xpbd::AngleConstraintId angle_knee1_id, angle_knee2_id;
    xpbd::AngleConstraintId angle_toes1_id, angle_toes2_id;

    xpbd::Entity *entity;

    xpbd::Particle *shoulder;
    xpbd::Particle *pelvis;
    xpbd::Particle *ancle1;
    xpbd::Particle *ancle2;
    xpbd::Particle *knee1;
    xpbd::Particle *knee2;
    xpbd::Particle *toes1;
    xpbd::Particle *toes2;

    xpbd::AngleConstraint *angle_pelvis1;
    xpbd::AngleConstraint *angle_pelvis2;
    xpbd::AngleConstraint *angle_knee1;
    xpbd::AngleConstraint *angle_knee2;
    xpbd::AngleConstraint *angle_toes1;
    xpbd::AngleConstraint *angle_toes2;

    xpbd::AngularServo *servo_pelvis1;
    xpbd::AngularServo *servo_pelvis2;
    xpbd::AngularServo *servo_knee1;
    xpbd::AngularServo *servo_knee2;
    xpbd::AngularServo *servo_toes1;
    xpbd::AngularServo *servo_toes2;

    float target_speed = 0.0f;
    const float target_speed_min = -1.0f;
    const float target_speed_max = 3.0f;

    float target_height = 0.0f;
    const float target_height_min = 0.5f;
    const float target_height_max = 1.0f;

    float prev_pelvis_x = 0.0f;
    size_t tilted_since_step = 0;

    void set_reward(State &state)
    {
        float foot_y = std::min({ancle1->pos.y, ancle2->pos.y, toes1->pos.y, toes2->pos.y});
        float h_err = (pelvis->pos.y - foot_y) - target_height;
        float height_reward = std::exp(-10.0f * h_err * h_err);

        float desired_lean = glm::radians(target_speed * 10.0f);
        float lean_err = (state.angle_spine - desired_lean) / glm::radians(30.0f);
        float lean_reward = std::exp(-10.0f * lean_err * lean_err);

        float action_diff = 0.0f;
        for (size_t i = 0; i < action_dimension; ++i)
        {
            float d = curr_action[i] - prev_action[i];
            action_diff += d * d;
        }
        float shake_penalty = 0.03f * action_diff;

        float tilted_penalty = 0.0f;
        if (tilted_since_step > 0)
            tilted_penalty = -0.1f;

        state.reward = height_reward * lean_reward //
                       - shake_penalty - tilted_penalty;
    }

    State get_state()
    {
        State state{};

        state.vel_x = (shoulder->vel.x + pelvis->vel.x) * 0.5f;
        state.vel_y = (shoulder->vel.y + pelvis->vel.y) * 0.5f;

        state.angle_spine = world.scene.get_angle(pelvis_id, shoulder_id);

        state.angle_pelvis1 = world.scene.get_angular_servo_angle(servo_pelvis1_id);
        state.angle_pelvis2 = world.scene.get_angular_servo_angle(servo_pelvis2_id);
        state.angle_knee1 = world.scene.get_angular_servo_angle(servo_knee1_id);
        state.angle_knee2 = world.scene.get_angular_servo_angle(servo_knee2_id);
        state.angle_toes1 = world.scene.get_angular_servo_angle(servo_toes1_id);
        state.angle_toes2 = world.scene.get_angular_servo_angle(servo_toes2_id);

        for (size_t i = 0; i < world.pecc.size(); i++)
        {
            if (ancle1_id == world.pecc[i].point || ancle1_id == world.pecc[i].edge1 || ancle1_id == world.pecc[i].edge2)
                state.touching1 = true;
            if (ancle2_id == world.pecc[i].point || ancle2_id == world.pecc[i].edge1 || ancle2_id == world.pecc[i].edge2)
                state.touching2 = true;

            if (toes1_id == world.pecc[i].point || toes1_id == world.pecc[i].edge1 || toes1_id == world.pecc[i].edge2)
                state.touching1 = true;
            if (toes2_id == world.pecc[i].point || toes2_id == world.pecc[i].edge1 || toes2_id == world.pecc[i].edge2)
                state.touching2 = true;
        }

        set_reward(state);

        if (std::abs(state.angle_spine) > glm::radians(70.0f))
        {
            if (tilted_since_step == 0)
                tilted_since_step = step_count;
            else if (step_count - tilted_since_step > 100)
                state.terminated = true;
        }
        else
            tilted_since_step = 0;

        if (pelvis->pos.x > 50 //
            || step_count >= step_count_max)
            state.truncated = true;
        return state;
    }

    StateObservations get_objervation(const State &state)
    {
        float foot_y = 0.0f;
        float current_height = 0.0f;
        if (ancle1 && ancle2 && toes1 && toes2 && pelvis)
        {
            foot_y = std::min({ancle1->pos.y, ancle2->pos.y, toes1->pos.y, toes2->pos.y});
            current_height = pelvis->pos.y - foot_y;
        }

        std::vector<float> observation = {
            state.vel_x,
            state.vel_y,
            current_height,
            target_height,
            current_height - target_height,
            target_speed,
            state.vel_x - target_speed,
            state.angle_spine,
            state.angle_pelvis1,
            state.angle_pelvis2,
            state.angle_knee1,
            state.angle_knee2,
            state.angle_toes1,
            state.angle_toes2,
            state.angle_spine - prev_state.angle_spine,
            state.angle_pelvis1 - prev_state.angle_pelvis1,
            state.angle_pelvis2 - prev_state.angle_pelvis2,
            state.angle_knee1 - prev_state.angle_knee1,
            state.angle_knee2 - prev_state.angle_knee2,
            state.angle_toes1 - prev_state.angle_toes1,
            state.angle_toes2 - prev_state.angle_toes2,
            state.touching1 ? 1.0f : 0.0f,
            state.touching2 ? 1.0f : 0.0f,
        };
        observation.insert(observation.end(), curr_action.begin(), curr_action.end());

        return observation;
    }
    StateTuple state_to_tuple(const State &state)
    {
        return std::make_tuple(get_objervation(state), state.reward, state.terminated, state.truncated);
    }
    size_t get_observation_dimension()
    {
        State state{};
        return get_objervation(state).size();
    }
    size_t get_action_dimension() const
    {
        return action_dimension;
    }
    bool sampling_allowed() const
    {
        return total_env_steps >= curriculum_start_step;
    }
    void sample()
    {
        std::uniform_real_distribution<float> prob(0.0f, 1.0f);
        float random_value = prob(gen);
        if (random_value < 0.2f)
        {
            target_speed = 0.0f;
        }
        else if (random_value < 0.60f)
        {
            std::uniform_real_distribution<float> speed(target_speed_min, 0.0f);
            target_speed = speed(gen);
        }
        else
        {
            std::uniform_real_distribution<float> speed(0.0f, target_speed_max);
            target_speed = speed(gen);
        }

        random_value = prob(gen);
        std::uniform_real_distribution<float> height(target_height_min, target_height_max);
        target_height = height(gen);
    }
    void set_target_speed(float speed)
    {
        target_speed = speed;
    }
    void set_target_height(float height)
    {
        target_height = height;
    }

    StateTuple reset()
    {
        step_count = 0;
        world.init();
        world.stop_update();
        world.drag = drag;

        world.scene.spawn_entity("ground", {0, -4});
        entity_id = world.scene.spawn_entity("person", glm::vec2(0.0f, 0.0f));

        entity = world.scene.entity_storage.get(entity_id);

        pelvis_id = entity->particles_ids[0];
        shoulder_id = entity->particles_ids[1];

        servo_pelvis1_id = entity->angular_servo_ids[0];
        servo_pelvis2_id = entity->angular_servo_ids[1];
        servo_knee1_id = entity->angular_servo_ids[2];
        servo_knee2_id = entity->angular_servo_ids[3];
        servo_toes1_id = entity->angular_servo_ids[4];
        servo_toes2_id = entity->angular_servo_ids[5];

        angle_pelvis1_id = entity->angle_constraint_ids[0];
        angle_pelvis2_id = entity->angle_constraint_ids[1];
        angle_knee1_id = entity->angle_constraint_ids[2];
        angle_knee2_id = entity->angle_constraint_ids[3];
        angle_toes1_id = entity->angle_constraint_ids[4];
        angle_toes2_id = entity->angle_constraint_ids[5];

        knee1_id = entity->particles_ids[3];
        knee2_id = entity->particles_ids[4];
        ancle1_id = entity->particles_ids[5];
        ancle2_id = entity->particles_ids[6];
        toes1_id = entity->particles_ids[7];
        toes2_id = entity->particles_ids[8];

        angle_pelvis1 = world.scene.angle_constraint_storage.get(angle_pelvis1_id);
        angle_pelvis2 = world.scene.angle_constraint_storage.get(angle_pelvis2_id);
        angle_knee1 = world.scene.angle_constraint_storage.get(angle_knee1_id);
        angle_knee2 = world.scene.angle_constraint_storage.get(angle_knee2_id);
        angle_toes1 = world.scene.angle_constraint_storage.get(angle_toes1_id);
        angle_toes2 = world.scene.angle_constraint_storage.get(angle_toes2_id);

        servo_pelvis1 = world.scene.angular_servo_storage.get(servo_pelvis1_id);
        servo_pelvis2 = world.scene.angular_servo_storage.get(servo_pelvis2_id);
        servo_knee1 = world.scene.angular_servo_storage.get(servo_knee1_id);
        servo_knee2 = world.scene.angular_servo_storage.get(servo_knee2_id);
        servo_toes1 = world.scene.angular_servo_storage.get(servo_toes1_id);
        servo_toes2 = world.scene.angular_servo_storage.get(servo_toes2_id);

        pelvis = world.scene.particle_storage.get(pelvis_id);
        shoulder = world.scene.particle_storage.get(shoulder_id);
        ancle1 = world.scene.particle_storage.get(ancle1_id);
        ancle2 = world.scene.particle_storage.get(ancle2_id);
        knee1 = world.scene.particle_storage.get(knee1_id);
        knee2 = world.scene.particle_storage.get(knee2_id);
        toes1 = world.scene.particle_storage.get(toes1_id);
        toes2 = world.scene.particle_storage.get(toes2_id);

        /// positioning
        std::uniform_real_distribution<float> prob(0.0f, 1.0f);
        std::uniform_real_distribution<float> angle_dist(-10.0f, 30.0f);

        float spawn_angle = glm::radians(angle_dist(gen));
        float cos_a = std::cos(spawn_angle);
        float sin_a = std::sin(spawn_angle);

        glm::vec2 pivot = pelvis->pos;
        for (auto p_id : entity->particles_ids)
        {
            if (auto *p = world.scene.particle_storage.get(p_id))
            {
                glm::vec2 rel = p->pos - pivot;
                glm::vec2 rotated(
                    rel.x * cos_a - rel.y * sin_a,
                    rel.x * sin_a + rel.y * cos_a);
                p->pos = pivot + rotated;
                p->prev = p->pos;
            }
        }

        // move a bit
        std::uniform_real_distribution<float> dist(-0.1f, 0.1f);
        shoulder->pos.x += dist(gen);
        shoulder->prev.x = shoulder->pos.x;
        knee1->pos.x += dist(gen);
        knee1->prev.x = knee1->pos.x;
        knee2->pos.x += dist(gen);
        knee2->prev.x = knee2->pos.x;

        const float ground_surface_y = -1.0f;
        float min_particle_y = std::numeric_limits<float>::max();

        for (auto p_id : entity->particles_ids)
            if (auto *p = world.scene.particle_storage.get(p_id))
                min_particle_y = std::min(min_particle_y, p->pos.y);

        float y_offset = (ground_surface_y + 0.02f) - min_particle_y;
        for (auto p_id : entity->particles_ids)
        {
            if (auto *p = world.scene.particle_storage.get(p_id))
            {
                p->pos.y += y_offset;
                p->prev.y = p->pos.y;
            }
        }

        if (sampling_allowed())
        {
            sample();
        }
        else
        {
            target_speed = 1.5f;
            target_height = 0.7f;
        }

        curr_action = std::vector<float>(action_dimension, 0.0f);
        prev_action = std::vector<float>(action_dimension, 0.0f);
        prev_state = get_state();
        return state_to_tuple(prev_state);
    }

    StateTuple step(Action action)
    {
        if (action.size() == action_dimension)
        {
            auto map_action = [](float act, float min_rad, float max_rad)
            {
                // act has to be [-1; 1]
                float t = (act + 1.0f) * 0.5f; // [0, 1]
                return glm::mix(min_rad, max_rad, t);
            };
            servo_pelvis1->target_angle = map_action(action[0], angle_pelvis1->min_angle, angle_pelvis1->max_angle);
            servo_pelvis2->target_angle = map_action(action[1], angle_pelvis2->min_angle, angle_pelvis2->max_angle);
            servo_knee1->target_angle = map_action(action[2], angle_knee1->min_angle, angle_knee1->max_angle);
            servo_knee2->target_angle = map_action(action[3], angle_knee2->min_angle, angle_knee2->max_angle);
            servo_toes1->target_angle = map_action(action[4], angle_toes1->min_angle, angle_toes1->max_angle);
            servo_toes2->target_angle = map_action(action[5], angle_toes2->min_angle, angle_toes2->max_angle);
        }

        for (size_t s = 0; s < steps_per_action; s++)
        {
            step_count++;
            total_env_steps++;
            world.step();
        }

        std::swap(curr_action, prev_action);
        curr_action = action;
        State current_state = get_state();
        StateTuple result = state_to_tuple(current_state);
        prev_state = current_state;
        return result;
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
} // namespace environment