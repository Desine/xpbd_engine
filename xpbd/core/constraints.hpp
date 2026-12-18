#pragma once
#include "particle.hpp"
#include "storage/handles.hpp"

#include "glm/glm.hpp"
#include <vector>

namespace xpbd
{
    struct DistanceConstraint
    {
        ParticleId p1_id;
        ParticleId p2_id;
        Particle* p1_ref = nullptr;
        Particle* p2_ref = nullptr;
        float min_dist;
        float max_dist;
        float compliance;
        float lambda = 0.0f;
    };

    struct RailConstraint
    {
        ParticleId p_id;
        ParticleId edge1_id, edge2_id;
        Particle* p_ref = nullptr;
        Particle* edge1_ref = nullptr;
        Particle* edge2_ref = nullptr;
        bool clamped;
        float end_offset;
        float compliance_along;
        float compliance_perp;
        float lambda_along = 0.0f;
        float lambda_perp = 0.0f;
    };

    struct AngleConstraint
    {
        ParticleId p1_id, p2_id;
        ParticleId p3_id, p4_id;
        Particle* p1_ref = nullptr;
        Particle* p2_ref = nullptr;
        Particle* p3_ref = nullptr;
        Particle* p4_ref = nullptr;
        float min_angle_rad;
        float max_angle_rad;
        float compliance;
        float lambda = 0.0f;
    };

    struct VolumeConstraint
    {
        std::vector<ParticleId> ids;
        std::vector<Particle*> refs;
        float volume;
        float rest_pressure = 1.0f;
        float compliance;
        float lambda = 0.0f;
    };

} // namespace xpbd