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
        float angle_toes1 = 0.0f;
        float angle_toes2 = 0.0f;
        bool touching1 = false;
        bool touching2 = false;

        float reward = 0.0f;
        bool fell = false;
        bool timeout = false;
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

    float drag = 1.0f;

    size_t step_count = 0;
    size_t step_count_max = 1000;

    size_t steps_per_action = 5;
    xpbd::World world{};

    xpbd::EntityId entity_id;
    xpbd::AngularServoId servo_pelvis1_id, servo_pelvis2_id;
    xpbd::AngularServoId servo_knee1_id, servo_knee2_id;
    xpbd::AngularServoId servo_toes1_id, servo_toes2_id;
    xpbd::ParticleId pelvis_id, shoulder_id;
    xpbd::ParticleId knee1_id, knee2_id;
    xpbd::ParticleId ancle1_id, ancle2_id;
    xpbd::ParticleId toes1_id, toes2_id;

    float start_pelvis_y = 0.0f;
    size_t last_lead_hip = 0;
    float target_vel_y = 0.0f;

    std::mt19937 gen{std::random_device{}()};

    State prev_state{};
    Action curr_action{};
    Action prev_action{};

    void set_reward(State &state)
    {
        float pelvis_y = world.scene.particle_storage.get(pelvis_id)->pos.y;

        if (glm::degrees(glm::abs(state.angle_spine)) > 60.0f || pelvis_y < start_pelvis_y - 0.45f)
        {
            state.fell = true;
            state.reward = -20.0f;
            return;
        }
        
        float alive_bonus = 0.25f;

        // 1. Главная награда: отслеживание целевой скорости (максимум 2.5 при точном попадании)
        // Гауссово ядро дает сильный градиент к цели и не обрезается в ноль
        float vel_error = state.vel_x - target_vel_y;
        float vel_reward = 2.5f * std::exp(-2.0f * vel_error * vel_error);

        // 2. Бонус за шаги: только если агент движется в НУЖНУЮ сторону (вперед или назад)
        float ancle1_x = world.scene.particle_storage.get(ancle1_id)->pos.x;
        float ancle2_x = world.scene.particle_storage.get(ancle2_id)->pos.x;

        size_t current_lead_hip = (ancle1_x > ancle2_x + 0.12f) ? 1 : ((ancle2_x > ancle1_x + 0.12f) ? 2 : last_lead_hip);

        float step_bonus = 0.0f;
        bool moving_right_direction = (target_vel_y > 0.15f && state.vel_x > 0.1f) ||
                                      (target_vel_y < -0.15f && state.vel_x < -0.1f);

        if (current_lead_hip != 0 && current_lead_hip != last_lead_hip)
        {
            last_lead_hip = current_lead_hip;
            if (moving_right_direction)
            {
                // Масштабируем бонус точностью попадания в скорость, чтобы не разгонялся сверх цели
                float speed_match = std::exp(-1.5f * vel_error * vel_error);
                step_bonus = 2.0f * speed_match;
            }
        }

        // 3. Штраф за движение в противоположную сторону от цели
        float wrong_dir_penalty = 0.0f;
        if (target_vel_y * state.vel_x < -0.05f)
        {
            wrong_dir_penalty = -1.5f * glm::abs(state.vel_x - target_vel_y);
        }

        // 4. Стабилизация корпуса и высоты + штраф за лишние рывки при остановке (target_vel_y == 0)
        float height_penalty = -0.5f * glm::abs(pelvis_y - start_pelvis_y);
        float spine_penalty = -0.3f * glm::abs(state.angle_spine);

        state.reward = alive_bonus + vel_reward + step_bonus + wrong_dir_penalty + height_penalty + spine_penalty;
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
        xpbd::AngularServo *toes1 = world.scene.angular_servo_storage.get(servo_toes1_id);
        xpbd::AngularServo *toes2 = world.scene.angular_servo_storage.get(servo_toes2_id);

        if (shoulder && pelvis && pelvis1 && pelvis2 && knee1 && knee2 && toes1 && toes2)
        {
            state.vel_x = (shoulder->vel.x + pelvis->vel.x) * 0.5f;
            state.vel_y = (shoulder->vel.y + pelvis->vel.y) * 0.5f;

            state.angle_spine = get_angle(pelvis_id, shoulder_id);

            state.angle_pelvis1 = get_angle(pelvis1->id1, pelvis1->id2, pelvis1->id3, pelvis1->id4);
            state.angle_pelvis2 = get_angle(pelvis2->id1, pelvis2->id2, pelvis2->id3, pelvis2->id4);
            state.angle_knee1 = get_angle(knee1->id1, knee1->id2, knee1->id3, knee1->id4);
            state.angle_knee2 = get_angle(knee2->id1, knee2->id2, knee2->id3, knee2->id4);
            state.angle_toes1 = get_angle(toes1->id1, toes1->id2, toes1->id3, toes1->id4);
            state.angle_toes2 = get_angle(toes2->id1, toes2->id2, toes2->id3, toes2->id4);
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

            if (toes1_id == world.pecc[i].point || toes1_id == world.pecc[i].edge1 || toes1_id == world.pecc[i].edge2)
                state.touching1 = true;
            if (toes2_id == world.pecc[i].point || toes2_id == world.pecc[i].edge1 || toes2_id == world.pecc[i].edge2)
                state.touching2 = true;
        }

        set_reward(state);

        if (pelvis->pos.x > 50) state.timeout = true;
        if (step_count >= step_count_max) state.timeout = true;
        return state;
    }

    StateObservations get_objervation(const State &state)
    {
        std::vector<float> observation = {
            state.vel_x,
            state.vel_y,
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
        observation.push_back(target_vel_y);

        return observation;
    }
    StateTuple state_to_tuple(const State &state)
    {
        return std::make_tuple(get_objervation(state), state.reward, state.fell, state.timeout);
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
    void sample_target_velocity()
    {
        std::uniform_real_distribution<float> move(0.0f, 1.0f);
        float random_value = move(gen);
        if (random_value < 0.2f)
        {
            target_vel_y = 0.0f;
        }
        else if (random_value < 0.60f)
        {
            std::uniform_real_distribution<float> speed(-1.5f, 0.0f);
            target_vel_y = speed(gen);
        }
        else
        {
            std::uniform_real_distribution<float> speed(0.0f, 3.0f);
            target_vel_y = speed(gen);
        }
    }
    void set_target_velocity(float vel)
    {
        target_vel_y = vel;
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
            servo_toes1_id = entity->angular_servo_ids[8];
            servo_toes2_id = entity->angular_servo_ids[9];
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

            if (pelvis && shoulder && knee1 && knee2 && ancle1 && ancle2)
            {
                std::uniform_real_distribution<float> dist(-0.2f, 0.2f);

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

        sample_target_velocity();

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
        if (action.size() >= action_dimension)
        {
            auto map_action = [](float act, float min_deg, float max_deg)
            {
                // act has to be [-1; 1]
                float t = (act + 1.0f) * 0.5f; // [0, 1]
                return glm::radians(glm::mix(min_deg, max_deg, t));
            };

            auto &storage = world.scene.angular_servo_storage;
            if (auto *s = storage.get(servo_pelvis1_id)) s->target_angle = map_action(action[0], -10.0f, 140);
            if (auto *s = storage.get(servo_pelvis2_id)) s->target_angle = map_action(action[1], -10.0f, 140);
            if (auto *s = storage.get(servo_knee1_id)) s->target_angle = map_action(action[2], -130.0f, -10);
            if (auto *s = storage.get(servo_knee2_id)) s->target_angle = map_action(action[3], -130.0f, -10);
            if (auto *s = storage.get(servo_toes1_id)) s->target_angle = map_action(action[4], 20.0f, 130.0f);
            if (auto *s = storage.get(servo_toes2_id)) s->target_angle = map_action(action[5], 20.0f, 130.0f);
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