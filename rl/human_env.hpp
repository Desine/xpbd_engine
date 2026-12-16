#pragma once
#include "env_base.hpp"
#include "xpbd/core/actuators.hpp"
#include "xpbd/solver/actuators.hpp"
#include "xpbd/core/entity.hpp"
#include "xpbd/core/storage/handles.hpp"
#include "xpbd/utils.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <print>
#include <vector>
#include <math.h>

namespace xbpd_rl
{

struct HumanObservations
{
    float pelvis_height = 0.0f;

    float angle_spine = 0.0f;
    float omega_spine = 0.0f;

    float angle_pelvis1 = 0.0f, omega_pelvis1 = 0.0f;
    float angle_pelvis2 = 0.0f, omega_pelvis2 = 0.0f;
    float angle_knee1 = 0.0f, omega_knee1 = 0.0f;
    float angle_knee2 = 0.0f, omega_knee2 = 0.0f;

    float angle_shoulder1 = 0.0f, omega_shoulder1 = 0.0f;
    float angle_shoulder2 = 0.0f, omega_shoulder2 = 0.0f;
    float angle_elbow1 = 0.0f, omega_elbow1 = 0.0f;
    float angle_elbow2 = 0.0f, omega_elbow2 = 0.0f;

    float grf_pelvis = 0.0f;
    float grf_shoulder = 0.0f;
    float grf_head = 0.0f;

    float grf_knee1 = 0.0f;
    float grf_knee2 = 0.0f;

    float grf_elbow1 = 0.0f;
    float grf_elbow2 = 0.0f;
    float grf_hand1 = 0.0f;
    float grf_hand2 = 0.0f;

    glm::vec2 grf_foot1{0.0f, 0.0f};
    glm::vec2 grf_foot2{0.0f, 0.0f};
};

class HumanEnv : public EnvBase<HumanObservations>
{
public:
    using Base = EnvBase<HumanObservations>;

    xpbd::Scene &scene = world.scene;

    HumanEnv()
    {
        max_episode_duration_sec = 20.0f;
        steps_per_action = 3;

        action_dimension = 4;
    }

    float target_speed_m1_1 = 0.0f;
    const float running_speed = 4.0f;

    float target_pelvis_height = 0.0f;
    const float target_pelvis_height_min = 0.5f;
    const float target_pelvis_height_max = 0.9f;

    glm::vec2 surface_pos{0.0f, 0.0f};
    glm::vec2 surface_vel{0.0f, 0.0f};
    glm::vec2 surface_normal{0.0f, 1.0f};
    glm::vec2 surface_tangent{1.0f, 0.0f};

    float rel_tangent_vel = 0.0f;
    float velocity_lag_integral = 0.0f;

    enum class GaitMode : int
    {
        STAND = 0,
        WALK = 1,
        RUN = 2
    };

    float gait_phase = 0.0f;
    float gait_freq = 0.0f;
    GaitMode gait_mode = GaitMode::WALK;
    float foot1_contact_time = 0.0f;
    float foot2_contact_time = 0.0f;

    xpbd::ParticleId rail_top_id;
    xpbd::ParticleId rail_bottom_id;
    xpbd::RailConstraintId rail_constraint_id_pelvis;
    xpbd::RailConstraintId rail_constraint_id_shoulder;
    xpbd::Particle *rail_top = nullptr, *rail_bottom = nullptr;
    xpbd::RailConstraint *rail_constraint_pelvis = nullptr;
    xpbd::RailConstraint *rail_constraint_shoulder = nullptr;

    std::vector<glm::vec2> default_positions;

    xpbd::EntityId entity_id{};

    xpbd::ParticleId pelvis_id{}, shoulder_id{}, head_id{};
    xpbd::ParticleId knee1_id{}, knee2_id{};
    xpbd::ParticleId foot1_id{}, foot2_id{};
    xpbd::ParticleId elbow1_id{}, elbow2_id{};
    xpbd::ParticleId palm1_id{}, palm2_id{};

    xpbd::AngularServoId servo_pelvis1_id{}, servo_pelvis2_id{};
    xpbd::AngularServoId servo_knee1_id{}, servo_knee2_id{};
    xpbd::AngularServoId servo_shoulder1_id{}, servo_shoulder2_id{};
    xpbd::AngularServoId servo_elbow1_id{}, servo_elbow2_id{};

    xpbd::AngleConstraintId angle_pelvis1_id{}, angle_pelvis2_id{};
    xpbd::AngleConstraintId angle_knee1_id{}, angle_knee2_id{};
    xpbd::AngleConstraintId angle_shoulder1_id{}, angle_shoulder2_id{};
    xpbd::AngleConstraintId angle_elbow1_id{}, angle_elbow2_id{};

    xpbd::Entity *entity = nullptr;

    xpbd::Particle *shoulder = nullptr, *pelvis = nullptr, *head = nullptr;
    xpbd::Particle *foot1 = nullptr, *foot2 = nullptr;
    xpbd::Particle *knee1 = nullptr, *knee2 = nullptr;
    xpbd::Particle *elbow1 = nullptr, *elbow2 = nullptr;
    xpbd::Particle *palm1 = nullptr, *palm2 = nullptr;

    xpbd::AngleConstraint *angle_pelvis1 = nullptr, *angle_pelvis2 = nullptr;
    xpbd::AngleConstraint *angle_knee1 = nullptr, *angle_knee2 = nullptr;
    xpbd::AngleConstraint *angle_shoulder1 = nullptr, *angle_shoulder2 = nullptr;
    xpbd::AngleConstraint *angle_elbow1 = nullptr, *angle_elbow2 = nullptr;

    xpbd::AngularServo *servo_pelvis1 = nullptr, *servo_pelvis2 = nullptr;
    xpbd::AngularServo *servo_knee1 = nullptr, *servo_knee2 = nullptr;
    xpbd::AngularServo *servo_shoulder1 = nullptr, *servo_shoulder2 = nullptr;
    xpbd::AngularServo *servo_elbow1 = nullptr, *servo_elbow2 = nullptr;

    void set_control_axes(const ControlAxes &axes) override
    {
        float ax_speed = glm::clamp(axes[0], -1.0f, 1.0f);
        target_speed_m1_1 = ax_speed;

        float ax_height = glm::clamp(axes[1], -1.0f, 1.0f);
        target_pelvis_height = glm::mix(target_pelvis_height_min, target_pelvis_height_max, (ax_height + 1.0f) * 0.5f);

        // В set_control_axes:
        if (glm::abs(axes[2]) < 0.33f)
            gait_mode = GaitMode::STAND;
        else if (glm::abs(axes[2]) < 0.66f)
            gait_mode = GaitMode::WALK;
        else
            gait_mode = GaitMode::RUN;
    }

    float get_pelvis_height() const
    {
        if (!entity) return 0.0f;
        return glm::dot(pelvis->pos - surface_pos, surface_normal);
    }

    float get_target_speed() const
    {
        if (gait_mode == GaitMode::STAND)
            return target_speed_m1_1 * 0.8f;
        if (gait_mode == GaitMode::WALK)
            return target_speed_m1_1 * 1.8f;
        return target_speed_m1_1 * running_speed;
    }

    float compute_gait_phase_reward(const HumanObservations &obs) const
    {
        if (!entity || !foot1 || !foot2) return 0.0f;

        constexpr float lift_height_stand = 0.2f;
        constexpr float lift_height_walk = 0.3f;
        constexpr float lift_height_run = 0.5f;

        float target_lift = 0.0f;
        float grounded_ratio = 1.0f;

        if (gait_mode == GaitMode::STAND)
        {
            if (std::abs(target_speed_m1_1) <= 0.1f)
            {
                grounded_ratio = 1.0f;
                target_lift = 0.0f;
            }
            else
            {
                grounded_ratio = 0.9f;
                target_lift = lift_height_stand;
            }
        }
        else if (gait_mode == GaitMode::WALK)
        {
            grounded_ratio = 0.6f;
            target_lift = lift_height_walk;
        }
        else // GaitMode::RUN
        {
            grounded_ratio = 0.3f;
            target_lift = lift_height_run;
        }

        auto get_desired_foot_height = [&](float phase) -> float
        {
            if (phase <= grounded_ratio || grounded_ratio >= 1.0f)
                return 0.0f;

            float scaled = (phase - grounded_ratio) / (1.0f - grounded_ratio);

            float height_ratio = glm::sin(glm::pi<float>() * scaled);

            return height_ratio * target_lift;
        };

        float phase1 = gait_phase;
        float phase2 = std::fmod(gait_phase + 0.5f, 1.0f);

        float target_h1 = get_desired_foot_height(phase1);
        float target_h2 = get_desired_foot_height(phase2);

        float relative_h1 = std::max(0.0f, glm::dot(foot1->pos - surface_pos, surface_normal));
        float relative_h2 = std::max(0.0f, glm::dot(foot2->pos - surface_pos, surface_normal));

        float err1 = relative_h1 - target_h1;
        float err2 = relative_h2 - target_h2;
        constexpr float pressision = 50.0f;

        float rew1 = std::exp(-pressision * err1 * err1);
        float rew2 = std::exp(-pressision * err2 * err2);
        float sync = 0.7f;
        float height_rew = (1.0f - sync + sync * rew1) //
                           * (1.0f - sync + sync * rew2);
        return height_rew;
    }

    float compute_motion_penalty() const
    {
        float action_rate_sq = 0.0f;
        float action_accel_sq = 0.0f;

        for (size_t a = 0; a < action_dimension; ++a)
        {
            float d1 = curr_action[a] - prev_action[a];
            float d2 = curr_action[a] - 2.0f * prev_action[a] + prev_prev_action[a];

            action_rate_sq += d1 * d1;
            action_accel_sq += d2 * d2;
        }

        const xpbd::AngularServo *servos[8] = {
            servo_pelvis1, servo_pelvis2, servo_knee1, servo_knee2,
            servo_shoulder1, servo_shoulder2, servo_elbow1, servo_elbow2};

        float power_penalty = 0.0f;
        float joint_vel_sq = 0.0f;
        for (int i = 0; i < 8; ++i)
        {
            xpbd::AngularData data;
            const auto *s = servos[i];
            xpbd::get_angular_data(scene.particle_storage, s->id1, s->id2, s->id3, s->id4, data);

            float angle_err = s->target_angle_rad - data.angle_rad;
            float est_torque = glm::clamp(s->kp * angle_err - s->kd * data.omega, -s->max_torque, s->max_torque);
            power_penalty += std::abs(est_torque * data.omega);
            joint_vel_sq += std::min(data.omega * data.omega, 400.0f);
        }

        float penalty = 0.0f;
        penalty -= 0.0f * action_rate_sq;
        penalty -= 0.000'1f * action_accel_sq;
        penalty -= 0.0f * joint_vel_sq;
        penalty -= 0.000'01f * power_penalty;

        return penalty;
    }

    float compute_reward(const HumanObservations &obs) override
    {
        if (!entity) return 0.0f;

        float speed_err = rel_tangent_vel - get_target_speed();
        float speed_rew = std::exp(-2.0f * speed_err * speed_err);

        // float height_err = get_pelvis_height() - target_pelvis_height;
        // float height_rew = std::exp(-15.0f * height_err * height_err);

        float spine_err = obs.angle_spine + glm::radians(5.0f);
        float upright_rew = std::exp(-5.0f * spine_err * spine_err);

        float off_pen = -std::abs(foot1->pos.x - pelvis->pos.x) - std::abs(foot2->pos.x - pelvis->pos.x);

        float alive_bonus = 0.0f;

        // if (action_sum < 100'000) return //
        //  compute_gait_phase_reward(obs)  //
        //            + 0.2f * off_pen      //
        //         ;

        // if (action_sum < 50'000) return       //
        //     compute_gait_phase_reward(obs)    //
        //         // * (0.0f + 1.0f * height_rew)  //
        //         * (0.4f + 0.6f * upright_rew) //
        //     + 0.6f * off_pen                  //
        //                                       //    + compute_motion_penalty()                                 //
        //     ;

        return                                //
            alive_bonus                       //
            + compute_gait_phase_reward(obs)  //
                //   * height_rew                //
                  * (0.5f + 0.5f * speed_rew) //
            + 0.1f * upright_rew              //
            + compute_motion_penalty()        //
            ;
    }

    State evaluate_state(const HumanObservations &obs) override
    {
        State state{};
        if (!entity) return state;

        state.reward = compute_reward(obs);

        bool bad_contact = (obs.grf_knee1 + obs.grf_knee2 + obs.grf_pelvis) > 0.0f;
        bool tilted = glm::abs(glm::degrees(obs.angle_spine) + 5.0f) > 60.0f;
        bool low = get_pelvis_height() < 0.5f;
        bool slow = velocity_lag_integral > 1.8f;

        // if (action_sum < 50'000)
        // {
        //     float off_pen = std::abs(foot1->pos.x - pelvis->pos.x) + std::abs(foot2->pos.x - pelvis->pos.x);
        //     if (off_pen > 1.0f)
        //     {
        //         state.reward -= 5.0f;
        //         state.terminated = true;
        //         return state;
        //     }
        // }

        if (tilted || low)
        {
            // state.reward -= 5.0f;
            state.terminated = true;
            return state;
        }

        float episode_duration_sec = world_steps_to_seconds(step_count);
        bool timeout = action_sum < 300'000 && (episode_duration_sec > max_episode_duration_sec);
        if (std::abs(pelvis->pos.x) > 45.0f || timeout)
            state.truncated = true;

        return state;
    }

    void sample() override
    {
        target_speed_m1_1 = prob_0_1() < 0.2f ? 0.0f : prob_m1_1();

        float r = prob_0_1();
        if (r < 0.4f)
            gait_mode = GaitMode::STAND;
        else if (r < 0.7f)
            gait_mode = GaitMode::WALK;
        else
            gait_mode = GaitMode::RUN;

        target_pelvis_height = glm::mix(target_pelvis_height_min, target_pelvis_height_max, prob_0_1());
    }

    void update_world() override
    {
        // rail_constraint_shoulder->compliance_perp = 1.0f;

        // if (action_sum < 100'000)
        // {
        //     rail_top->pos.y = 2.5f;
        //     rail_bottom->pos.y = 0.3f;
        // }
        // else
        // if (action_sum < 150'000)
        // {
        //     const float speed = get_target_speed() * ramp(0, 150'000);
        //     rail_top->pos.x += speed * dt_step;
        //     rail_top->prev.x += speed * dt_step;
        //     rail_bottom->pos.x += speed * dt_step;
        //     rail_bottom->prev.x += speed * dt_step;

        //     rail_constraint_pelvis->compliance_perp = 0.0f;
        //     // rail_constraint_shoulder->compliance_perp = 0.001f;

        //     rail_top->pos.y = 2.5f;
        //     rail_top->prev.y = rail_top->pos.y;
        //     rail_bottom->pos.y = 0.3f;
        //     rail_bottom->prev.y = rail_bottom->pos.y;
        // }
        // else
        // {
            rail_constraint_pelvis->compliance_perp = 1.0f;
            rail_constraint_shoulder->compliance_perp = 1.0f;
        // }

        const size_t period_steps = seconds_to_world_steps(7.0f);
        if (period_steps > 0 && step_count > 0 && step_count % period_steps == 0)
        {
            sample();
        }
    }

    HumanObservations collect_observations() override
    {
        if (gait_mode == GaitMode::STAND)
            gait_freq = 1.0f;                                      // 1.0 Гц
        else if (gait_mode == GaitMode::WALK)                      //
            gait_freq = 1.4f + 0.4f * std::abs(target_speed_m1_1); // 1.4 - 1.8 Гц
        else if (gait_mode == GaitMode::RUN)
            gait_freq = 2.3f + 0.5f * std::abs(target_speed_m1_1); // 2.3 - 2.8 Гц

        gait_phase = std::fmod(gait_phase + dt_action * gait_freq, 1.0f);

        HumanObservations obs{};

        obs.angle_spine = scene.get_angle_rad(pelvis_id, shoulder_id);
        obs.omega_spine = (action_count > 0) ? (obs.angle_spine - prev_obs.angle_spine) / dt_action : 0.0f;

        auto read_joint = [&](const xpbd::AngularServo *s, float &ang, float &omg)
        {
            xpbd::AngularData data;
            xpbd::get_angular_data(scene.particle_storage, s->id1, s->id2, s->id3, s->id4, data);
            ang = data.angle_rad;
            omg = data.omega;
        };

        read_joint(servo_pelvis1, obs.angle_pelvis1, obs.omega_pelvis1);
        read_joint(servo_pelvis2, obs.angle_pelvis2, obs.omega_pelvis2);
        read_joint(servo_knee1, obs.angle_knee1, obs.omega_knee1);
        read_joint(servo_knee2, obs.angle_knee2, obs.omega_knee2);
        read_joint(servo_shoulder1, obs.angle_shoulder1, obs.omega_shoulder1);
        read_joint(servo_shoulder2, obs.angle_shoulder2, obs.omega_shoulder2);
        read_joint(servo_elbow1, obs.angle_elbow1, obs.omega_elbow1);
        read_joint(servo_elbow2, obs.angle_elbow2, obs.omega_elbow2);

        const float body_weight_impulse = 75.0f * 9.81f * dt_step;
        const float inv_weight = (body_weight_impulse > 1e-8f) ? (1.0f / body_weight_impulse) : 1.0f;

        float total_foot_impulse = 0.0f;
        glm::vec2 weighted_pos{0.0f, 0.0f};
        glm::vec2 weighted_vel{0.0f, 0.0f};
        glm::vec2 weighted_normal{0.0f, 0.0f};

        for (const auto &c : world.pecc)
        {
            float normal_mag = std::abs(c.lambdaN) * inv_weight;

            if (c.point == pelvis) obs.grf_pelvis += normal_mag;
            if (c.point == shoulder) obs.grf_shoulder += normal_mag;
            if (c.point == head) obs.grf_head += normal_mag;

            if (c.point == knee1) obs.grf_knee1 += normal_mag;
            if (c.point == knee2) obs.grf_knee2 += normal_mag;

            if (c.point == elbow1) obs.grf_elbow1 += normal_mag;
            if (c.point == elbow2) obs.grf_elbow2 += normal_mag;
            if (c.point == palm1) obs.grf_hand1 += normal_mag;
            if (c.point == palm2) obs.grf_hand2 += normal_mag;

            if (c.point == foot1 || c.point == foot2)
            {
                glm::vec2 n = (c.n.y >= 0.0f) ? c.n : -c.n;
                glm::vec2 tangent(n.y, -n.x);

                float f_normal = normal_mag;
                float f_tangent = glm::dot(c.n * c.lambdaN + glm::vec2(-c.n.y, c.n.x) * c.lambda_t, tangent) * inv_weight;
                glm::vec2 local_force(f_tangent, f_normal);

                if (c.point == foot1) obs.grf_foot1 += local_force;
                if (c.point == foot2) obs.grf_foot2 += local_force;

                if (normal_mag > 1e-4f)
                {
                    glm::vec2 c_pos = glm::mix(c.edge1->pos, c.edge2->pos, c.t);
                    glm::vec2 c_vel = glm::mix(c.edge1->vel, c.edge2->vel, c.t);

                    weighted_pos += c_pos * normal_mag;
                    weighted_vel += c_vel * normal_mag;
                    weighted_normal += n * normal_mag;
                    total_foot_impulse += normal_mag;
                }
            }
        }

        if (total_foot_impulse > 0.05f)
        {
            surface_pos = weighted_pos / total_foot_impulse;
            surface_vel = weighted_vel / total_foot_impulse;
            float n_len = glm::length(weighted_normal);
            if (n_len > 1e-5f)
            {
                surface_normal = weighted_normal / n_len;
                surface_tangent = glm::vec2(surface_normal.y, -surface_normal.x);
            }
        }
        else
        {
            surface_pos += surface_vel * dt_action;
        }

        obs.pelvis_height = get_pelvis_height();

        glm::vec2 body_vel = 0.5f * (pelvis->vel + shoulder->vel);
        rel_tangent_vel = glm::dot(body_vel - surface_vel, surface_tangent);

        bool c1 = obs.grf_foot1.y > 0.15f;
        bool c2 = obs.grf_foot2.y > 0.15f;
        foot1_contact_time = c1 ? (foot1_contact_time + dt_action) : 0.0f;
        foot2_contact_time = c2 ? (foot2_contact_time + dt_action) : 0.0f;

        return obs;
    }

    size_t flatten_observations(const HumanObservations &obs) override
    {
        size_t i = 0;

        // 1. general
        observation[i++] = obs.pelvis_height;
        observation[i++] = target_pelvis_height;
        observation[i++] = target_speed_m1_1;

        observation[i++] = gait_mode == GaitMode::STAND ? 1.0f : 0.0f;
        observation[i++] = gait_mode == GaitMode::WALK ? 1.0f : 0.0f;
        observation[i++] = gait_mode == GaitMode::RUN ? 1.0f : 0.0f;

        observation[i++] = std::sin(glm::two_pi<float>() * gait_phase);
        observation[i++] = std::cos(glm::two_pi<float>() * gait_phase);
        observation[i++] = gait_freq;

        // 2. angle
        observation[i++] = obs.angle_spine;

        observation[i++] = obs.angle_pelvis1;
        observation[i++] = obs.angle_pelvis2;
        observation[i++] = obs.angle_knee1;
        observation[i++] = obs.angle_knee2;

        observation[i++] = obs.angle_shoulder1;
        observation[i++] = obs.angle_shoulder2;
        observation[i++] = obs.angle_elbow1;
        observation[i++] = obs.angle_elbow2;

        // 3. velocity (rad/s)
        observation[i++] = obs.omega_spine;

        observation[i++] = obs.omega_pelvis1;
        observation[i++] = obs.omega_pelvis2;
        observation[i++] = obs.omega_knee1;
        observation[i++] = obs.omega_knee2;

        observation[i++] = obs.omega_shoulder1;
        observation[i++] = obs.omega_shoulder2;
        observation[i++] = obs.omega_elbow1;
        observation[i++] = obs.omega_elbow2;

        // 4. contacts
        observation[i++] = obs.grf_pelvis;
        observation[i++] = obs.grf_shoulder;
        observation[i++] = obs.grf_head;

        observation[i++] = obs.grf_knee1;
        observation[i++] = obs.grf_knee2;
        observation[i++] = obs.grf_foot1.x;
        observation[i++] = obs.grf_foot1.y;
        observation[i++] = obs.grf_foot2.x;
        observation[i++] = obs.grf_foot2.y;

        observation[i++] = obs.grf_elbow1;
        observation[i++] = obs.grf_elbow2;
        observation[i++] = obs.grf_hand1;
        observation[i++] = obs.grf_hand2;

        // 5. prev action
        for (size_t a = 0; a < action_dimension; ++a)
            observation[i++] = curr_action[a];
        return i;
    }

    StateTuple reset() override
    {
        if (!entity_id.valid())
        {
            world.init();
            world.stop_update();

            scene.spawn_entity("ground", {0, 0});
            entity_id = scene.spawn_entity("person", {0.0f, 0.0f});

            entity = scene.entity_storage.get(entity_id);

            // particle ids
            pelvis_id = entity->particles_ids[0];
            shoulder_id = entity->particles_ids[1];
            head_id = entity->particles_ids[2];

            knee1_id = entity->particles_ids[3];
            knee2_id = entity->particles_ids[4];
            foot1_id = entity->particles_ids[5];
            foot2_id = entity->particles_ids[6];
            elbow1_id = entity->particles_ids[7];
            elbow2_id = entity->particles_ids[8];
            palm1_id = entity->particles_ids[9];
            palm2_id = entity->particles_ids[10];

            // servo ids
            servo_pelvis1_id = entity->angular_servo_ids[0];
            servo_pelvis2_id = entity->angular_servo_ids[1];
            servo_knee1_id = entity->angular_servo_ids[2];
            servo_knee2_id = entity->angular_servo_ids[3];
            servo_shoulder1_id = entity->angular_servo_ids[4];
            servo_shoulder2_id = entity->angular_servo_ids[5];
            servo_elbow1_id = entity->angular_servo_ids[6];
            servo_elbow2_id = entity->angular_servo_ids[7];

            // angle constraint ids
            angle_pelvis1_id = entity->angle_constraint_ids[0];
            angle_pelvis2_id = entity->angle_constraint_ids[1];
            angle_knee1_id = entity->angle_constraint_ids[2];
            angle_knee2_id = entity->angle_constraint_ids[3];
            angle_shoulder1_id = entity->angle_constraint_ids[4];
            angle_shoulder2_id = entity->angle_constraint_ids[5];
            angle_elbow1_id = entity->angle_constraint_ids[6];
            angle_elbow2_id = entity->angle_constraint_ids[7];

            // angle constraint pointers
            angle_pelvis1 = scene.angle_constraint_storage.get(angle_pelvis1_id);
            angle_pelvis2 = scene.angle_constraint_storage.get(angle_pelvis2_id);
            angle_knee1 = scene.angle_constraint_storage.get(angle_knee1_id);
            angle_knee2 = scene.angle_constraint_storage.get(angle_knee2_id);
            angle_shoulder1 = scene.angle_constraint_storage.get(angle_shoulder1_id);
            angle_shoulder2 = scene.angle_constraint_storage.get(angle_shoulder2_id);
            angle_elbow1 = scene.angle_constraint_storage.get(angle_elbow1_id);
            angle_elbow2 = scene.angle_constraint_storage.get(angle_elbow2_id);

            // servo pointers
            servo_pelvis1 = scene.angular_servo_storage.get(servo_pelvis1_id);
            servo_pelvis2 = scene.angular_servo_storage.get(servo_pelvis2_id);
            servo_knee1 = scene.angular_servo_storage.get(servo_knee1_id);
            servo_knee2 = scene.angular_servo_storage.get(servo_knee2_id);
            servo_shoulder1 = scene.angular_servo_storage.get(servo_shoulder1_id);
            servo_shoulder2 = scene.angular_servo_storage.get(servo_shoulder2_id);
            servo_elbow1 = scene.angular_servo_storage.get(servo_elbow1_id);
            servo_elbow2 = scene.angular_servo_storage.get(servo_elbow2_id);

            // particle pointers
            pelvis = scene.particle_storage.get(pelvis_id);
            shoulder = scene.particle_storage.get(shoulder_id);
            head = scene.particle_storage.get(head_id);

            foot1 = scene.particle_storage.get(foot1_id);
            foot2 = scene.particle_storage.get(foot2_id);
            knee1 = scene.particle_storage.get(knee1_id);
            knee2 = scene.particle_storage.get(knee2_id);
            elbow1 = scene.particle_storage.get(elbow1_id);
            elbow2 = scene.particle_storage.get(elbow2_id);
            palm1 = scene.particle_storage.get(palm1_id);
            palm2 = scene.particle_storage.get(palm2_id);

            default_positions.clear();
            for (size_t i = 0; i < entity->particles_ids.size(); ++i)
            {
                xpbd::Particle *p = scene.particle_storage.get(entity->particles_ids[i]);
                default_positions.push_back(p->pos);
            }

            rail_top_id = scene.add_particle({0.0f, 5.0f}, 0);
            rail_bottom_id = scene.add_particle({0.0f, 0.0f}, 0);
            rail_constraint_id_pelvis = scene.add_rail_constraint(pelvis_id, rail_top_id, rail_bottom_id, 0.0f, 0.0f);
            rail_constraint_id_shoulder = scene.add_rail_constraint(shoulder_id, rail_top_id, rail_bottom_id, 0.0f, 0.0f);

            rail_top = scene.particle_storage.get(rail_top_id);
            rail_bottom = scene.particle_storage.get(rail_bottom_id);
            rail_constraint_pelvis = scene.rail_constraint_storage.get(rail_constraint_id_pelvis);
            rail_constraint_shoulder = scene.rail_constraint_storage.get(rail_constraint_id_shoulder);

            // xpbd::ParticleId anchor_pelvis_id = scene.add_particle(pelvis->pos, 0.0f);
            // anchor_pelvis = scene.particle_storage.get(anchor_pelvis_id);
            // xpbd::DistanceConstraintId anchor_dc_pelvis_id =
            //     scene.add_distance_constraint(anchor_pelvis_id, pelvis_id, 1.0f);
            // anchor_dc_pelvis = scene.distance_constraint_storage.get(anchor_dc_pelvis_id);
        }

        // Случайный начальный наклон
        float spawn_speed = 0.5f * prob_m1_1();
        float speed_variance = 0.1f;
        float spawn_angle_deg = 10 * prob_m1_1();

        if (action_sum < 100'000)
        {
            spawn_speed = 0.0f;
            speed_variance = 0.0f;
            spawn_angle_deg = 0.0f;
        }

        glm::mat2 rot = Utils::rotation_matrix_deg(spawn_angle_deg);

        for (size_t i = 0; i < default_positions.size(); ++i)
        {
            xpbd::Particle *p = scene.particle_storage.get(entity->particles_ids[i]);

            p->pos = rot * default_positions[i];
            p->pos.y += 0.1f;
            p->prev = p->pos;
            float vel_x = spawn_speed + speed_variance * prob_m1_1();
            p->vel = glm::vec2(vel_x, 0.0f);
        }

        // init
        world.drag = 1;
        world.pecc.clear();

        prev_obs = HumanObservations{};
        gait_phase = prob_0_1();

        surface_pos = {0.0f, 0.0f};
        surface_vel = {0.0f, 0.0f};
        surface_normal = {0.0f, 1.0f};
        surface_tangent = {1.0f, 0.0f};
        rel_tangent_vel = 0.0f;
        velocity_lag_integral = 0.0f;

        servo_pelvis1->target_angle_rad = 0.0f;
        servo_pelvis2->target_angle_rad = 0.0f;
        servo_knee1->target_angle_rad = 0.0f;
        servo_knee2->target_angle_rad = 0.0f;

        rail_top->pos = {0.0f, 5.0f};
        rail_top->prev = rail_top->pos;
        rail_bottom->pos = {0.0f, 0.0f};
        rail_bottom->prev = rail_bottom->pos;

        rail_constraint_pelvis->compliance_along = 0.0f;
        rail_constraint_pelvis->compliance_perp = 0.0f;
        rail_constraint_shoulder->compliance_along = 0.0f;
        rail_constraint_shoulder->compliance_perp = 0.0f;

        return Base::reset();
    }

    void apply_action(const Action &action) override
    {
        if (action.size() != action_dimension)
            std::println("Error. void apply_action(const Action &action) override: action.size() != action_dimension");

        auto map_action = [](float act, float min_rad, float max_rad)
        {
            float clamped = glm::clamp(act, -1.0f, 1.0f);
            float t = 0.5f * (clamped + 1.0f);
            return glm::mix(min_rad, max_rad, t);
        };

        servo_pelvis1->target_angle_rad = map_action(action[0], angle_pelvis1->min_angle_rad, angle_pelvis1->max_angle_rad);
        servo_pelvis2->target_angle_rad = map_action(action[1], angle_pelvis2->min_angle_rad, angle_pelvis2->max_angle_rad);
        servo_knee1->target_angle_rad = map_action(action[2], angle_knee1->min_angle_rad, angle_knee1->max_angle_rad);
        servo_knee2->target_angle_rad = map_action(action[3], angle_knee2->min_angle_rad, angle_knee2->max_angle_rad);

        // servo_shoulder1->target_angle_rad = map_action(action[4], angle_shoulder1->min_angle_rad, angle_shoulder1->max_angle_rad);
        // servo_shoulder2->target_angle_rad = map_action(action[5], angle_shoulder2->min_angle_rad, angle_shoulder2->max_angle_rad);
        // servo_elbow1->target_angle_rad = map_action(action[6], angle_elbow1->min_angle_rad, angle_elbow1->max_angle_rad);
        // servo_elbow2->target_angle_rad = map_action(action[7], angle_elbow2->min_angle_rad, angle_elbow2->max_angle_rad);
    }
};
} // namespace xbpd_rl