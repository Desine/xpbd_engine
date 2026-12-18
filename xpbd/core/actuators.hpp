#pragma once
#include "particle.hpp"
#include "storage/handles.hpp"

#include "glm/glm.hpp"

namespace xpbd
{
    struct AngularData
    {
        glm::vec2 grad1;
        glm::vec2 grad2;
        float invI1;
        float invI2;
        float invI;
        float angle_rad;
        float omega;
    };

    struct AngularMotor
    {
        ParticleId p1_id, p2_id;
        ParticleId p3_id, p4_id;
        Particle* p1_ref = nullptr;
        Particle* p2_ref = nullptr;
        Particle* p3_ref = nullptr;
        Particle* p4_ref = nullptr;
        float target_rpm;
        float max_torque;
    };

    struct AngularServo
    {
        ParticleId p1_id, p2_id;
        ParticleId p3_id, p4_id;
        Particle* p1_ref = nullptr;
        Particle* p2_ref = nullptr;
        Particle* p3_ref = nullptr;
        Particle* p4_ref = nullptr;
        float target_angle_rad;
        float kp;
        float kd;
        float max_torque;
    };

} // namespace xpbd