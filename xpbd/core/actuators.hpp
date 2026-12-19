#pragma once
#include "storage/handles.hpp"

#include "glm/glm.hpp"

namespace xpbd
{
    struct AngularData
    {
        glm::vec2 grad1;
        glm::vec2 grad2;
        float inv_i1;
        float inv_i2;
        float inv_i;
        float angle_rad;
        float omega;
    };
    struct AngularMotor
    {
        ParticleId id1, id2;
        ParticleId id3, id4;
        float target_rpm;
        float max_torque;
    };
    struct AngularServo
    {
        ParticleId id1, id2;
        ParticleId id3, id4;
        float target_angle_rad;
        float kp;
        float kd;
        float max_torque;
    };
} // namespace xpbd