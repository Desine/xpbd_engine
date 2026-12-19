#pragma once
#include "xpbd/core/particle.hpp"
#include "xpbd/core/storage/component_storage.hpp"

namespace xpbd
{
void iterate(ParticleStorage &ps, float dt, const glm::vec2 &gravity, float drag);
void update_velocities(ParticleStorage &ps, float inv_dt);
} // namespace xpbd