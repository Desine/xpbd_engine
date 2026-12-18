#include "particle.hpp"
#include "xpbd/core/particle.hpp"
#include "xpbd/core/storage/component_storage.hpp"

namespace xpbd
{
void iterate(ParticleStorage &particle_storage, float dt, const glm::vec2 &gravity, float drag)
{
    const glm::vec2 gravityStep = gravity * dt;
    const float dragDt = drag * dt;
    const bool hasDrag = (dragDt > 0.0f);

    const size_t count = particle_storage.size();
    for (size_t i = 0; i < count; ++i)
    {
        Particle *particle = particle_storage.at(i);

        if (particle->w == 0.0f)
            continue;

        particle->vel += gravityStep;

        if (hasDrag)
        {
            float speedSq = glm::dot(particle->vel, particle->vel);
            float k = dragDt * particle->w;
            float x = k * k * speedSq;
            float invDamping = 1.0f / (1.0f + 0.5f * x);
            particle->vel *= invDamping;
        }

        particle->prev = particle->pos;
        particle->pos += particle->vel * dt;
    }
}

void update_velocities(ParticleStorage &particle_storage, float dt)
{
    for (size_t i = 0; i < particle_storage.size(); ++i)
    {
        Particle *particle = particle_storage.at(i);
        particle->vel = (particle->pos - particle->prev) / dt;
    }
}
} // namespace xpbd
