#include "volume_constraints.hpp"
#include "xpbd/core/particle.hpp"
#include "xpbd/core/constraints.hpp"
#include "xpbd/core/storage/component_storage.hpp"
#include "../utils.hpp"

#include <cstddef>
#include <vector>

namespace xpbd
{
float polygon_area(
    const std::vector<Particle *> refs)
{
    const size_t size = refs.size();
    if (size < 3)
        return 0.0f;

    float area = 0.0f;

    for (size_t i = 0; i < size; ++i)
    {
        const auto *p1 = refs[i];
        const auto *p2 = refs[(i + 1) % size];

        if (!p1 || !p2)
            return 0.0f;

        area += Utils::cross(p1->pos, p2->pos);
    }

    return area * 0.5f;
}

void solve_volume_constraints(
    VolumeConstraintStorage &vc,
    float dt)
{
    for (size_t i = 0; i < vc.size(); ++i)
        solve_volume_constraint(*vc.at(i), dt);
}

void solve_volume_constraint(
    VolumeConstraint &vc,
    float dt)
{
    const size_t size = vc.refs.size();

    float volume = polygon_area(vc.refs);
    float C = volume - vc.volume * vc.rest_pressure;

    float denom = 0.0f;
    std::vector<glm::vec2> grads(size);

    for (size_t i = 0; i < size; ++i)
    {
        const Particle *particlePrev = vc.refs[(i + size - 1) % size];
        const Particle *particleNext = vc.refs[(i + 1) % size];
        const Particle *particle = vc.refs[i];

        if (!particlePrev || !particleNext || !particle)
            return;

        const glm::vec2 &pi_prev = particlePrev->pos;
        const glm::vec2 &pi_next = particleNext->pos;

        glm::vec2 grad = 0.5f * Utils::perp_cw(pi_next - pi_prev);

        grads[i] = grad;

        float wi = particle->w;
        denom += wi * glm::dot(grad, grad);
    }

    float alpha_tilde = vc.compliance / (dt * dt);
    denom += alpha_tilde;

    if (denom < 1e-6f)
        return;

    float deltaLambda =
        (-C - alpha_tilde * vc.lambda) / denom;

    vc.lambda += deltaLambda;

    for (size_t i = 0; i < size; ++i)
    {
        Particle *particle = vc.refs[i];

        if (!particle)
            return;

        float wi = particle->w;

        particle->pos +=
            wi * deltaLambda * grads[i];
    }
}

void reset_volume_constraints_lambdas(
    VolumeConstraintStorage &vc)
{
    for (size_t i = 0; i < vc.size(); ++i)
        vc.at(i)->lambda = 0.0f;
}
} // namespace xpbd
