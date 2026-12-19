#include "volume_constraints.hpp"
#include "xpbd/core/particle.hpp"
#include "xpbd/core/constraints.hpp"
#include "xpbd/core/storage/component_storage.hpp"
#include "../utils.hpp"

#include <vector>

namespace xpbd
{
float polygon_area(
    const ParticleStorage &storage,
    const std::vector<ParticleId> &ids)
{
    if (ids.size() < 3)
        return 0.0f;

    float area = 0.0f;

    for (size_t i = 0; i < ids.size(); ++i)
    {
        const auto *p1 = storage.get(ids[i]);
        const auto *p2 = storage.get(ids[(i + 1) % ids.size()]);

        if (!p1 || !p2)
            return 0.0f;

        area += Utils::cross(p1->pos, p2->pos);
    }

    return area * 0.5f;
}

void solve_volume_constraints(
    ParticleStorage &ps,
    VolumeConstraintStorage &vc,
    float dt)
{
    for (size_t i = 0; i < vc.size(); ++i)
        solve_volume_constraint(ps, *vc.at(i), dt);
}

void solve_volume_constraint(
    ParticleStorage &ps,
    VolumeConstraint &vc,
    float dt)
{
    const std::vector<ParticleId> &indices = vc.indices;
    size_t size = indices.size();

    float volume = polygon_area(ps, indices);
    float c = volume - vc.volume * vc.rest_pressure;

    float denom = 0.0f;
    std::vector<glm::vec2> grads(size);

    for (size_t i = 0; i < size; ++i)
    {
        const Particle *p = ps.get(indices[i]);
        const Particle *next = ps.get(indices[(i + 1) % size]);
        const Particle *prev = ps.get(indices[(i + size - 1) % size]);

        glm::vec2 grad = 0.5f * Utils::perp_cw(next->pos - prev->pos);

        grads[i] = grad;

        denom += p->w * glm::dot(grad, grad);
    }

    float alpha_tilde = vc.compliance / (dt * dt);
    denom += alpha_tilde;

    if (denom < 1e-6f)
        return;

    float delta_lambda = (-c - alpha_tilde * vc.lambda) / denom;

    vc.lambda += delta_lambda;

    for (size_t i = 0; i < size; ++i)
    {
        Particle *p = ps.get(indices[i]);

        p->pos += p->w * delta_lambda * grads[i];
    }
}

void reset_volume_constraints_lambdas(
    VolumeConstraintStorage &vc)
{
    for (size_t i = 0; i < vc.size(); ++i)
        vc.at(i)->lambda = 0.0f;
}
} // namespace xpbd
