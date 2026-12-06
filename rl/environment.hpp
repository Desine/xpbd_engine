#pragma once
#include "xpbd/core/actuators.hpp"
#include "xpbd/core/entity.hpp"
#include "xpbd/core/storage/handles.hpp"
#include "xpbd/core/world.hpp"
#include "xpbd/utils.hpp"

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
        bool touching1 = false;
        bool touching2 = false;

        float reward = 0.0f;
        bool fell = false;
        bool timeout = false;
    };

    using StateObservations = std::vector<float>;
    using StateTuple = std::tuple<std::vector<float>, float, bool, bool>;
    using Action = std::vector<float>;
    /*
    float angle_pelvis1;
    float angle_pelvis2;
    float angle_knee1;
    float angle_knee2;
    */

    float drag = 10.0f;

    size_t step_count = 0;
    size_t step_count_max = 1000;

    size_t steps_per_action = 5;
    xpbd::World world{};

    xpbd::EntityId entity_id;
    xpbd::ParticleId pelvis_id, shoulder_id;
    xpbd::AngularServoId servo_pelvis1_id, servo_pelvis2_id, servo_knee1_id, servo_knee2_id;
    xpbd::ParticleId knee1_id, knee2_id;
    xpbd::ParticleId ancle1_id, ancle2_id;

    float start_pelvis_y = 0.0f;
    size_t last_lead_hip = 0;

    State prev_state{};
    Action curr_action{};
    Action prev_action{};

    void set_reward(State &state)
    {
        float pelvis_y = world.scene.particle_storage.get(pelvis_id)->pos.y;

        // 1. Падение (угол спины > 60 град или таз упал слишком низко)
        if (glm::degrees(glm::abs(state.angle_spine)) > 60.0f || pelvis_y < start_pelvis_y - 0.45f)
        {
            state.fell = true;
            state.reward = -20.0f;
            return;
        }

        // 2. Бонус за выживание (гарантирует, что жить дольше всегда выгоднее, чем упасть)
        float alive_bonus = 1.0f;

        // 3. Награда за движение вперед
        float forward_reward = 0.0f;
        if (state.vel_x > 0.05f)
        {
            float target_vel = 1.5f;
            float vel_error = glm::abs(state.vel_x - target_vel);
            forward_reward = 2.0f * glm::exp(-2.0f * vel_error);
        }
        else
        {
            // Легкий штраф за движение назад
            forward_reward = 0.5f * glm::clamp(state.vel_x, -0.5f, 0.0f);
        }

        // 4. Смена ног местами (борьба с подтягиванием на одной ноге)
        float ancle1_x = world.scene.particle_storage.get(ancle1_id)->pos.x;
        float ancle2_x = world.scene.particle_storage.get(ancle2_id)->pos.x;

        size_t current_lead_hip = (ancle1_x > ancle2_x + 0.12f) ? 1 : ((ancle2_x > ancle1_x + 0.12f) ? 2 : last_lead_hip);

        float step_bonus = 0.0f;
        if (current_lead_hip != 0 && current_lead_hip != last_lead_hip && state.vel_x > 0.15f)
        {
            step_bonus = 3.0f;
            last_lead_hip = current_lead_hip;
        }

        // Штраф за волочение обеих ног по земле
        float contact_penalty = 0.0f;
        if (state.touching1 && state.touching2 && state.vel_x > 0.3f)
        {
            contact_penalty = -0.2f;
        }

        // 5. Плавность (уменьшили вес с -0.5 до -0.05, чтобы не душить исследование на старте)
        float action_diff = 0.0f;
        if (prev_action.size() == curr_action.size())
        {
            for (size_t i = 0; i < curr_action.size(); ++i)
            {
                float diff = curr_action[i] - prev_action[i];
                action_diff += diff * diff;
            }
        }
        float jitter_penalty = -0.05f * action_diff;

        // 6. Стабилизация корпуса и высоты (мягкие штрафы)
        float upright_penalty = -0.5f * glm::abs(state.angle_spine);
        float height_penalty = -0.5f * glm::abs(pelvis_y - start_pelvis_y);

        float total = alive_bonus + forward_reward + step_bonus + contact_penalty + jitter_penalty + upright_penalty + height_penalty;

        // Защита: награда за шаг в стоячем положении никогда не меньше 0.0f
        state.reward = glm::max(total, 0.0f);
    }

    State get_state()
    {
        State state{};

        xpbd::Particle *shoulder = world.scene.particle_storage.get(shoulder_id);
        xpbd::Particle *pelvis = world.scene.particle_storage.get(pelvis_id);
        xpbd::AngularServo *pelvis1 = world.scene.angular_servo_storage.get(servo_pelvis1_id);
        xpbd::AngularServo *pelvis2 = world.scene.angular_servo_storage.get(servo_pelvis2_id);
        xpbd::AngularServo *knee1 = world.scene.angular_servo_storage.get(servo_knee1_id);
        xpbd::AngularServo *knee2 = world.scene.angular_servo_storage.get(servo_knee2_id);

        if (shoulder && pelvis && pelvis1 && pelvis2 && knee1 && knee2)
        {
            state.vel_x = (shoulder->vel.x + pelvis->vel.x) * 0.5f;
            state.vel_y = (shoulder->vel.y + pelvis->vel.y) * 0.5f;

            state.angle_spine = get_angle(pelvis_id, shoulder_id);

            state.angle_pelvis1 = get_angle(pelvis1->id1, pelvis1->id2, pelvis1->id3, pelvis1->id4);
            state.angle_pelvis2 = get_angle(pelvis2->id1, pelvis2->id2, pelvis2->id3, pelvis2->id4);
            state.angle_knee1 = get_angle(knee1->id1, knee1->id2, knee1->id3, knee1->id4);
            state.angle_knee2 = get_angle(knee2->id1, knee2->id2, knee2->id3, knee2->id4);
        }
        else
        {
            state.timeout = true;
            return state;
        }

        for (size_t i = 0; i < world.pecc.size(); i++)
        {
            if (ancle1_id == world.pecc[i].point || ancle1_id == world.pecc[i].edge1 || ancle1_id == world.pecc[i].edge2)
                state.touching1 = true;
            if (ancle2_id == world.pecc[i].point || ancle2_id == world.pecc[i].edge1 || ancle2_id == world.pecc[i].edge2)
                state.touching2 = true;
        }

        set_reward(state);

        if (pelvis->pos.x > 50) state.timeout = true;
        if (step_count >= step_count_max) state.timeout = true;
        return state;
    }

    StateTuple state_to_tuple(const State &state)
    {
        std::vector<float> observation = {
            state.vel_x,
            state.vel_y,
            state.angle_spine,
            state.angle_pelvis1,
            state.angle_pelvis2,
            state.angle_knee1,
            state.angle_knee2,
            state.angle_spine - prev_state.angle_spine,
            state.angle_pelvis1 - prev_state.angle_pelvis1,
            state.angle_pelvis2 - prev_state.angle_pelvis2,
            state.angle_knee1 - prev_state.angle_knee1,
            state.angle_knee2 - prev_state.angle_knee2,
            state.touching1 ? 1.0f : 0.0f,
            state.touching2 ? 1.0f : 0.0f,
        };
        observation.insert(observation.end(), curr_action.begin(), curr_action.end());

        return std::make_tuple(std::move(observation), state.reward, state.fell, state.timeout);
    }
    StateTuple reset()
    {
        step_count = 0;
        world.init();
        world.stop_update();
        world.drag = drag;

        world.scene.spawn_entity("ground", {0, -4});
        entity_id = world.scene.spawn_entity("person", glm::vec2(0.0f, 0.0f));

        if (auto *entity = world.scene.entity_storage.get(entity_id))
        {
            pelvis_id = entity->particles_ids[0];
            shoulder_id = entity->particles_ids[1];
            servo_pelvis1_id = entity->angular_servo_ids[0];
            servo_pelvis2_id = entity->angular_servo_ids[1];
            servo_knee1_id = entity->angular_servo_ids[2];
            servo_knee2_id = entity->angular_servo_ids[3];
            knee1_id = entity->particles_ids[3];
            knee2_id = entity->particles_ids[4];
            ancle1_id = entity->particles_ids[5];
            ancle2_id = entity->particles_ids[6];

            auto *pelvis = world.scene.particle_storage.get(pelvis_id);
            auto *shoulder = world.scene.particle_storage.get(shoulder_id);
            auto *ancle1 = world.scene.particle_storage.get(ancle1_id);
            auto *ancle2 = world.scene.particle_storage.get(ancle2_id);
            auto *knee1 = world.scene.particle_storage.get(knee1_id);
            auto *knee2 = world.scene.particle_storage.get(knee2_id);

            if (pelvis && shoulder && ancle1 && ancle2)
            {
                static thread_local std::mt19937 gen(std::random_device{}());
                std::uniform_real_distribution<float> dist(-0.15f, 0.15f);

                pelvis->pos.x += dist(gen);
                shoulder->pos.x += dist(gen);
                knee1->pos.x += dist(gen);
                knee2->pos.x += dist(gen);
                ancle1->pos.x += dist(gen);
                ancle2->pos.x += dist(gen);

                start_pelvis_y = pelvis->pos.y;
            }
            last_lead_hip = 0;
        }

        curr_action = std::vector<float>(4, 0.0f);
        prev_action = std::vector<float>(4, 0.0f);
        prev_state = get_state();
        return state_to_tuple(prev_state);
    }

    glm::vec2 get_pos(xpbd::ParticleId pid)
    {
        auto *p = world.scene.particle_storage.get(pid);
        return p ? p->pos : glm::vec2(0.0f, 0.0f);
    }
    float get_angle(xpbd::ParticleId p1, xpbd::ParticleId p2, xpbd::ParticleId p3, xpbd::ParticleId p4)
    {
        glm::vec2 pos[4];
        pos[0] = get_pos(p1);
        pos[1] = get_pos(p2);
        pos[2] = get_pos(p3);
        pos[3] = get_pos(p4);

        return Utils::relative_angle_rad(pos[1] - pos[0], pos[3] - pos[2]);
    }
    float get_angle(xpbd::ParticleId p1, xpbd::ParticleId p2)
    {
        glm::vec2 pos[4];
        pos[0] = get_pos(p1);
        pos[1] = get_pos(p2);

        return Utils::relative_angle_rad(pos[1] - pos[0], glm::vec2(0.0f, 1.0f));
    }
    StateTuple step(Action action)
    {
        if (action.size() >= 4)
        {
            auto map_action = [](float act, float min_deg, float max_deg)
            {
                // act has to be [-1; 1]
                float t = (act + 1.0f) * 0.5f; // [0, 1]
                return glm::radians(glm::mix(min_deg, max_deg, t));
            };

            if (auto *s = world.scene.angular_servo_storage.get(servo_pelvis1_id)) s->target_angle = map_action(action[0], -10.0f, 140);
            if (auto *s = world.scene.angular_servo_storage.get(servo_pelvis2_id)) s->target_angle = map_action(action[1], -10.0f, 140);
            if (auto *s = world.scene.angular_servo_storage.get(servo_knee1_id)) s->target_angle = map_action(action[2], -130.0f, -10);
            if (auto *s = world.scene.angular_servo_storage.get(servo_knee2_id)) s->target_angle = map_action(action[3], -130.0f, -10);
        }

        for (size_t s = 0; s < steps_per_action; s++)
        {
            step_count++;

            world.step();
        }

        prev_action = curr_action;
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