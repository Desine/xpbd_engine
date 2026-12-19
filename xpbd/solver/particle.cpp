#include "particle.hpp"
#include "xpbd/core/particle.hpp"
#include "xpbd/core/storage/component_storage.hpp"

namespace xpbd
{
void iterate(ParticleStorage &ps, float dt, const glm::vec2 &gravity, float drag)
{
    const glm::vec2 gravity_step = gravity * dt;
    const float drag_dt = drag * dt;
    const bool has_drag = (drag_dt > 0.0f);

    const size_t count = ps.size();
    for (size_t i = 0; i < count; ++i)
    {
        Particle *particle = ps.at(i);

        if (particle->w == 0.0f)
            continue;

        particle->vel += gravity_step;

        if (has_drag)
        {
            float speed_sq = glm::dot(particle->vel, particle->vel);
            float k = drag_dt * particle->w;
            float x = k * k * speed_sq;
            float inv_damping = 1.0f / (1.0f + 0.5f * x);
            particle->vel *= inv_damping;
        }

        particle->prev = particle->pos;
        particle->pos += particle->vel * dt;
    }
}

void update_velocities(ParticleStorage &ps, float inv_dt)
{
    for (size_t i = 0; i < ps.size(); ++i)
    {
        Particle *particle = ps.at(i);
        particle->vel = (particle->pos - particle->prev) * inv_dt;
    }
}
} // namespace xpbd
