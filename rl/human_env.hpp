#pragma once
#include "xpbd/core/actuators.hpp"
#include "xpbd/core/entity.hpp"
#include "xpbd/core/storage/handles.hpp"
#include "xpbd/core/world.hpp"
#include "env_base.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <limits>
#include <random>
#include <vector>

namespace xbpd_rl
{

struct HumanObservations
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
    float angle_shoulder1 = 0.0f;
    float angle_shoulder2 = 0.0f;
    float angle_elbow1 = 0.0f;
    float angle_elbow2 = 0.0f;
    bool pelvis_touching = false;
    bool shoulder_touching = false;
    bool head_touching = false;
    bool ankle_touching1 = false;
    bool ankle_touching2 = false;
    bool toes_touching1 = false;
    bool toes_touching2 = false;
    bool elbow_touching1 = false;
    bool elbow_touching2 = false;
    bool hand_touching1 = false;
    bool hand_touching2 = false;
};

class HumanEnv : public EnvBase<HumanObservations>
{
public:
    using Base = EnvBase<HumanObservations>;

    HumanEnv()
    {
        step_count_max = 1200;
        steps_per_action = 3;

        action_dimension = 10;
        curr_action.resize(action_dimension, 0.0f);
        prev_action.resize(action_dimension, 0.0f);
    }

    size_t observation_dimension = 48;

    float target_speed = 0.0f;
    const float target_speed_min = -1.0f;
    const float target_speed_max = 3.0f;

    float target_height = 0.0f;
    const float target_height_min = 1.0f;
    const float target_height_max = 1.6f;

    size_t tilted_since_step = 0;

    std::vector<glm::vec2> default_positions;

    xpbd::EntityId entity_id{};

    xpbd::ParticleId pelvis_id{}, shoulder_id{}, head_id{};
    xpbd::ParticleId knee1_id{}, knee2_id{};
    xpbd::ParticleId ankle1_id{}, ankle2_id{};
    xpbd::ParticleId toes1_id{}, toes2_id{};
    xpbd::ParticleId elbow1_id{}, elbow2_id{};
    xpbd::ParticleId palm1_id{}, palm2_id{};

    xpbd::AngularServoId servo_pelvis1_id{}, servo_pelvis2_id{};
    xpbd::AngularServoId servo_knee1_id{}, servo_knee2_id{};
    xpbd::AngularServoId servo_toes1_id{}, servo_toes2_id{};
    xpbd::AngularServoId servo_shoulder1_id{}, servo_shoulder2_id{};
    xpbd::AngularServoId servo_elbow1_id{}, servo_elbow2_id{};

    xpbd::AngleConstraintId angle_pelvis1_id{}, angle_pelvis2_id{};
    xpbd::AngleConstraintId angle_knee1_id{}, angle_knee2_id{};
    xpbd::AngleConstraintId angle_toes1_id{}, angle_toes2_id{};
    xpbd::AngleConstraintId angle_shoulder1_id{}, angle_shoulder2_id{};
    xpbd::AngleConstraintId angle_elbow1_id{}, angle_elbow2_id{};

    xpbd::Entity *entity = nullptr;

    xpbd::Particle *shoulder = nullptr, *pelvis = nullptr, *head = nullptr;
    xpbd::Particle *ankle1 = nullptr, *ankle2 = nullptr;
    xpbd::Particle *knee1 = nullptr, *knee2 = nullptr;
    xpbd::Particle *toes1 = nullptr, *toes2 = nullptr;
    xpbd::Particle *elbow1 = nullptr, *elbow2 = nullptr;
    xpbd::Particle *palm1 = nullptr, *palm2 = nullptr;

    xpbd::AngleConstraint *angle_pelvis1 = nullptr, *angle_pelvis2 = nullptr;
    xpbd::AngleConstraint *angle_knee1 = nullptr, *angle_knee2 = nullptr;
    xpbd::AngleConstraint *angle_toes1 = nullptr, *angle_toes2 = nullptr;
    xpbd::AngleConstraint *angle_shoulder1 = nullptr, *angle_shoulder2 = nullptr; // Добавлено
    xpbd::AngleConstraint *angle_elbow1 = nullptr, *angle_elbow2 = nullptr;

    xpbd::AngularServo *servo_pelvis1 = nullptr, *servo_pelvis2 = nullptr;
    xpbd::AngularServo *servo_knee1 = nullptr, *servo_knee2 = nullptr;
    xpbd::AngularServo *servo_toes1 = nullptr, *servo_toes2 = nullptr;
    xpbd::AngularServo *servo_shoulder1 = nullptr, *servo_shoulder2 = nullptr; // Добавлено
    xpbd::AngularServo *servo_elbow1 = nullptr, *servo_elbow2 = nullptr;

    void set_control_axes(const ControlAxes &axes) override
    {
        float ax_speed = glm::clamp(axes[0], -1.0f, 1.0f);
        target_speed = glm::mix(target_speed_min, target_speed_max, (ax_speed + 1.0f) * 0.5f);

        float ax_height = glm::clamp(axes[1], -1.0f, 1.0f);
        target_height = glm::mix(target_height_min, target_height_max, (ax_height + 1.0f) * 0.5f);
    }

    float get_height() const
    {
        if (!entity) return 0;

        float foot_y = std::min({ankle1->pos.y, ankle2->pos.y, toes1->pos.y, toes2->pos.y});
        return shoulder->pos.y - foot_y;
    }
    float compute_reward(const HumanObservations &obs) override
    {
        if (entity == nullptr) return 0;

        float height_err = get_height() - target_height;
        float height_reward = std::exp(-10 * height_err * height_err);

        float speed_err = obs.vel_x - target_speed;
        float speed_reward = std::exp(-5.0f * speed_err * speed_err);

        float action_diff = 0.0f;
        for (size_t a = 0; a < action_dimension; a++)
            action_diff += glm::abs(curr_action[a] - prev_action[a]);
        float shake_penalty = -0.01f * action_diff / action_dimension;

        bool is_tilted = std::abs(obs.angle_spine) > glm::radians(60.0f);
        float tilted_penalty = is_tilted ? -0.1f : 0;

        float head_touching_penalty = obs.head_touching ? -0.5 : 0;

        return speed_reward * height_reward //
               + tilted_penalty + shake_penalty + head_touching_penalty;
    }

    HumanObservations collect_observations() override
    {
        HumanObservations obs{};

        obs.vel_x = (shoulder->vel.x + pelvis->vel.x) * 0.5f;
        obs.vel_y = (shoulder->vel.y + pelvis->vel.y) * 0.5f;

        obs.angle_spine = world.scene.get_angle_rad(pelvis_id, shoulder_id);

        obs.angle_pelvis1 = world.scene.get_angular_servo_angle_rad(servo_pelvis1_id);
        obs.angle_pelvis2 = world.scene.get_angular_servo_angle_rad(servo_pelvis2_id);
        obs.angle_knee1 = world.scene.get_angular_servo_angle_rad(servo_knee1_id);
        obs.angle_knee2 = world.scene.get_angular_servo_angle_rad(servo_knee2_id);
        obs.angle_toes1 = world.scene.get_angular_servo_angle_rad(servo_toes1_id);
        obs.angle_toes2 = world.scene.get_angular_servo_angle_rad(servo_toes2_id);
        obs.angle_shoulder1 = world.scene.get_angular_servo_angle_rad(servo_shoulder1_id);
        obs.angle_shoulder2 = world.scene.get_angular_servo_angle_rad(servo_shoulder2_id);
        obs.angle_elbow1 = world.scene.get_angular_servo_angle_rad(servo_elbow1_id);
        obs.angle_elbow2 = world.scene.get_angular_servo_angle_rad(servo_elbow2_id);

        for (const auto &c : world.pecc)
        {
            obs.pelvis_touching |= pelvis == c.point;
            obs.shoulder_touching |= shoulder == c.point;
            obs.head_touching |= head == c.point;

            obs.ankle_touching1 |= ankle1 == c.point;
            obs.ankle_touching2 |= ankle2 == c.point;

            obs.toes_touching1 |= toes1 == c.point;
            obs.toes_touching2 |= toes2 == c.point;

            obs.elbow_touching1 |= elbow1 == c.point;
            obs.elbow_touching2 |= elbow2 == c.point;

            obs.hand_touching1 |= palm1 == c.point;
            obs.hand_touching2 |= palm2 == c.point;
        }

        return obs;
    }

    State evaluate_state(const HumanObservations &obs) override
    {
        State state{};

        state.reward = compute_reward(obs);

        bool is_tilted = std::abs(obs.angle_spine) > glm::radians(60.0f);
        if (is_tilted)
        {
            if (tilted_since_step == 0)
                tilted_since_step = episode_step;
            if (seconds(episode_step - tilted_since_step) > 3.0f)
            {
                state.terminated = true;
                state.reward -= 20.0f;
            }
        }
        else
            tilted_since_step = 0;

        if (pelvis->pos.x > 50.0f || episode_step >= step_count_max)
            state.truncated = true;

        return state;
    }

    std::vector<float> flatten_observations(const HumanObservations &obs) override
    {
        if (observation.size() == 0)
        {
            observation.resize(observation_dimension);
            return observation;
        }

        size_t i = 0;
        observation[i++] = obs.vel_x;
        observation[i++] = obs.vel_y;
        observation[i++] = target_speed;
        observation[i++] = get_height();
        observation[i++] = target_height;
        observation[i++] = obs.angle_spine;
        observation[i++] = obs.angle_pelvis1;
        observation[i++] = obs.angle_pelvis2;
        observation[i++] = obs.angle_knee1;
        observation[i++] = obs.angle_knee2;
        observation[i++] = obs.angle_toes1;
        observation[i++] = obs.angle_toes2;
        observation[i++] = obs.angle_shoulder1;
        observation[i++] = obs.angle_shoulder2;
        observation[i++] = obs.angle_elbow1;
        observation[i++] = obs.angle_elbow2;

        observation[i++] = obs.angle_spine - prev_obs.angle_spine;
        observation[i++] = obs.angle_pelvis1 - prev_obs.angle_pelvis1;
        observation[i++] = obs.angle_pelvis2 - prev_obs.angle_pelvis2;
        observation[i++] = obs.angle_knee1 - prev_obs.angle_knee1;
        observation[i++] = obs.angle_knee2 - prev_obs.angle_knee2;
        observation[i++] = obs.angle_toes1 - prev_obs.angle_toes1;
        observation[i++] = obs.angle_toes2 - prev_obs.angle_toes2;
        observation[i++] = obs.angle_shoulder1 - prev_obs.angle_shoulder1;
        observation[i++] = obs.angle_shoulder2 - prev_obs.angle_shoulder2;
        observation[i++] = obs.angle_elbow1 - prev_obs.angle_elbow1;
        observation[i++] = obs.angle_elbow2 - prev_obs.angle_elbow2;

        observation[i++] = obs.pelvis_touching ? 1.0f : 0.0f;
        observation[i++] = obs.shoulder_touching ? 1.0f : 0.0f;
        observation[i++] = obs.head_touching ? 1.0f : 0.0f;
        observation[i++] = obs.ankle_touching1 ? 1.0f : 0.0f;
        observation[i++] = obs.ankle_touching2 ? 1.0f : 0.0f;
        observation[i++] = obs.toes_touching1 ? 1.0f : 0.0f;
        observation[i++] = obs.toes_touching2 ? 1.0f : 0.0f;
        observation[i++] = obs.elbow_touching1 ? 1.0f : 0.0f;
        observation[i++] = obs.elbow_touching2 ? 1.0f : 0.0f;
        observation[i++] = obs.hand_touching1 ? 1.0f : 0.0f;
        observation[i++] = obs.hand_touching2 ? 1.0f : 0.0f;

        for (size_t a = 0; a < action_dimension; ++a)
            observation[i++] = curr_action[a];

        return observation;
    }

    void sample() override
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

        std::uniform_real_distribution<float> height(target_height_min, target_height_max);
        target_height = height(gen);
    }

    StateTuple reset() override
    {
        observation.resize(observation_dimension);

        tilted_since_step = 0;

        world.drag = 1;

        if (!entity_id.valid())
        {
            world.init();
            world.stop_update();

            world.scene.spawn_entity("ground", {0, -4});
            entity_id = world.scene.spawn_entity("person", glm::vec2(0.0f, 0.0f));

            entity = world.scene.entity_storage.get(entity_id);

            // particle ids
            pelvis_id = entity->particles_ids[0];
            shoulder_id = entity->particles_ids[1];
            head_id = entity->particles_ids[2];

            knee1_id = entity->particles_ids[3];
            knee2_id = entity->particles_ids[4];
            ankle1_id = entity->particles_ids[5];
            ankle2_id = entity->particles_ids[6];
            toes1_id = entity->particles_ids[7];
            toes2_id = entity->particles_ids[8];

            elbow1_id = entity->particles_ids[9];
            elbow2_id = entity->particles_ids[10];
            palm1_id = entity->particles_ids[11];
            palm2_id = entity->particles_ids[12];

            // servo ids
            servo_pelvis1_id = entity->angular_servo_ids[0];
            servo_pelvis2_id = entity->angular_servo_ids[1];
            servo_knee1_id = entity->angular_servo_ids[2];
            servo_knee2_id = entity->angular_servo_ids[3];
            servo_toes1_id = entity->angular_servo_ids[4];
            servo_toes2_id = entity->angular_servo_ids[5];
            servo_shoulder1_id = entity->angular_servo_ids[6];
            servo_shoulder2_id = entity->angular_servo_ids[7];
            servo_elbow1_id = entity->angular_servo_ids[8];
            servo_elbow2_id = entity->angular_servo_ids[9];

            // angle constraint ids
            angle_pelvis1_id = entity->angle_constraint_ids[0];
            angle_pelvis2_id = entity->angle_constraint_ids[1];
            angle_knee1_id = entity->angle_constraint_ids[2];
            angle_knee2_id = entity->angle_constraint_ids[3];
            angle_toes1_id = entity->angle_constraint_ids[4];
            angle_toes2_id = entity->angle_constraint_ids[5];
            angle_shoulder1_id = entity->angle_constraint_ids[6];
            angle_shoulder2_id = entity->angle_constraint_ids[7];
            angle_elbow1_id = entity->angle_constraint_ids[8];
            angle_elbow2_id = entity->angle_constraint_ids[9];

            // angle constraint pointers
            angle_pelvis1 = world.scene.angle_constraint_storage.get(angle_pelvis1_id);
            angle_pelvis2 = world.scene.angle_constraint_storage.get(angle_pelvis2_id);
            angle_knee1 = world.scene.angle_constraint_storage.get(angle_knee1_id);
            angle_knee2 = world.scene.angle_constraint_storage.get(angle_knee2_id);
            angle_toes1 = world.scene.angle_constraint_storage.get(angle_toes1_id);
            angle_toes2 = world.scene.angle_constraint_storage.get(angle_toes2_id);
            angle_shoulder1 = world.scene.angle_constraint_storage.get(angle_shoulder1_id);
            angle_shoulder2 = world.scene.angle_constraint_storage.get(angle_shoulder2_id);
            angle_elbow1 = world.scene.angle_constraint_storage.get(angle_elbow1_id);
            angle_elbow2 = world.scene.angle_constraint_storage.get(angle_elbow2_id);

            // servo pointers
            servo_pelvis1 = world.scene.angular_servo_storage.get(servo_pelvis1_id);
            servo_pelvis2 = world.scene.angular_servo_storage.get(servo_pelvis2_id);
            servo_knee1 = world.scene.angular_servo_storage.get(servo_knee1_id);
            servo_knee2 = world.scene.angular_servo_storage.get(servo_knee2_id);
            servo_toes1 = world.scene.angular_servo_storage.get(servo_toes1_id);
            servo_toes2 = world.scene.angular_servo_storage.get(servo_toes2_id);
            servo_shoulder1 = world.scene.angular_servo_storage.get(servo_shoulder1_id);
            servo_shoulder2 = world.scene.angular_servo_storage.get(servo_shoulder2_id);
            servo_elbow1 = world.scene.angular_servo_storage.get(servo_elbow1_id);
            servo_elbow2 = world.scene.angular_servo_storage.get(servo_elbow2_id);

            // particle pointers
            pelvis = world.scene.particle_storage.get(pelvis_id);
            shoulder = world.scene.particle_storage.get(shoulder_id);
            head = world.scene.particle_storage.get(head_id);

            ankle1 = world.scene.particle_storage.get(ankle1_id);
            ankle2 = world.scene.particle_storage.get(ankle2_id);
            knee1 = world.scene.particle_storage.get(knee1_id);
            knee2 = world.scene.particle_storage.get(knee2_id);
            toes1 = world.scene.particle_storage.get(toes1_id);
            toes2 = world.scene.particle_storage.get(toes2_id);

            elbow1 = world.scene.particle_storage.get(elbow1_id);
            elbow2 = world.scene.particle_storage.get(elbow2_id);
            palm1 = world.scene.particle_storage.get(palm1_id);
            palm2 = world.scene.particle_storage.get(palm2_id);

            default_positions.clear();
            for (size_t i = 0; i < entity->particles_ids.size(); ++i)
            {
                xpbd::Particle *p = world.scene.particle_storage.get(entity->particles_ids[i]);
                default_positions.push_back(p->pos);
            }
        }
        else
        {
            for (size_t i = 0; i < default_positions.size(); ++i)
            {
                xpbd::Particle *p = world.scene.particle_storage.get(entity->particles_ids[i]);
                p->pos = default_positions[i];
                p->vel = glm::vec2(0.0f, 0.0f);
            }
        }

        // Случайный начальный наклон
        std::uniform_real_distribution<float> angle_dist(-90.0f, 90.0f);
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

        // Небольшое случайное смещение суставов
        std::uniform_real_distribution push_dist(-0.1f, 0.1f);
        shoulder->pos.x += push_dist(gen);
        shoulder->prev.x = shoulder->pos.x;
        knee1->pos.x += push_dist(gen);
        knee1->prev.x = knee1->pos.x;
        knee2->pos.x += push_dist(gen);
        knee2->prev.x = knee2->pos.x;

        // Выравнивание над поверхностью земли
        const float ground_surface_y = -1.0f;
        float min_particle_y = std::numeric_limits<float>::max();
        for (auto p_id : entity->particles_ids)
        {
            if (auto *p = world.scene.particle_storage.get(p_id))
                min_particle_y = std::min(min_particle_y, p->pos.y);
        }
        float y_offset = (ground_surface_y + 0.02f) - min_particle_y;
        for (auto p_id : entity->particles_ids)
        {
            if (auto *p = world.scene.particle_storage.get(p_id))
            {
                p->pos.y += y_offset;
                p->prev.y = p->pos.y;
            }
        }
        return Base::reset();
    }
    void apply_action(const Action &action) override
    {
        auto map_action = [](float rest_deg, float act, float min_rad, float max_rad)
        {
            float clamped = glm::clamp(act, -1.0f, 1.0f);

            if (clamped < 0.0f)
                return glm::mix(glm::radians(rest_deg), min_rad, -clamped);
            else
                return glm::mix(glm::radians(rest_deg), max_rad, clamped);
        };
        servo_pelvis1->target_angle_rad = map_action(5, action[0], angle_pelvis1->min_angle_rad, angle_pelvis1->max_angle_rad);
        servo_pelvis2->target_angle_rad = map_action(5, action[1], angle_pelvis2->min_angle_rad, angle_pelvis2->max_angle_rad);
        servo_knee1->target_angle_rad = map_action(-10, action[2], angle_knee1->min_angle_rad, angle_knee1->max_angle_rad);
        servo_knee2->target_angle_rad = map_action(-10, action[3], angle_knee2->min_angle_rad, angle_knee2->max_angle_rad);
        servo_toes1->target_angle_rad = map_action(90, action[4], angle_toes1->min_angle_rad, angle_toes1->max_angle_rad);
        servo_toes2->target_angle_rad = map_action(90, action[5], angle_toes2->min_angle_rad, angle_toes2->max_angle_rad);

        servo_shoulder1->target_angle_rad = map_action(0, action[6], angle_shoulder1->min_angle_rad, angle_shoulder1->max_angle_rad);
        servo_shoulder2->target_angle_rad = map_action(0, action[7], angle_shoulder2->min_angle_rad, angle_shoulder2->max_angle_rad);
        servo_elbow1->target_angle_rad = map_action(0, action[8], angle_elbow1->min_angle_rad, angle_elbow1->max_angle_rad);
        servo_elbow2->target_angle_rad = map_action(0, action[9], angle_elbow2->min_angle_rad, angle_elbow2->max_angle_rad);
    }
};
} // namespace xbpd_rl