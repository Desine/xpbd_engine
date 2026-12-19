#include "distance_constraints.hpp"
#include "xpbd/core/particle.hpp"
#include "xpbd/core/constraints.hpp"
#include "xpbd/core/storage/component_storage.hpp"

namespace xpbd
{
void solve_distance_constraints(
    ParticleStorage &ps,
    DistanceConstraintStorage &dc,
    float dt)
{
    for (size_t i = 0; i < dc.size(); ++i)
        solve_distance_constraint(ps, *dc.at(i), dt);
}

void solve_distance_constraint(
    ParticleStorage &ps,
    DistanceConstraint &dc,
    float dt)
{
    Particle *p1 = ps.get(dc.id1);
    Particle *p2 = ps.get(dc.id2);

    const glm::vec2 delta = p1->pos - p2->pos;

    const float len2 = glm::dot(delta, delta);
    const float min_d2 = dc.min_dist * dc.min_dist;
    const float max_d2 = dc.max_dist * dc.max_dist;

    if (len2 >= min_d2 && len2 <= max_d2)
    {
        dc.lambda = 0.0f;
        return;
    }
    if (len2 < 1e-12f)
        return;

    const float len = std::sqrt(len2);
    const float c = (len < dc.min_dist) ? (len - dc.min_dist) : (len - dc.max_dist);

    glm::vec2 grad = delta / len;

    float alpha_tilde = dc.compliance / (dt * dt);
    float denom = p1->w + p2->w + alpha_tilde;

    float deltaLambda = (-c - alpha_tilde * dc.lambda) / (denom + 1e-6f);

    dc.lambda += deltaLambda;

    glm::vec2 correction = deltaLambda * grad;

    p1->pos += p1->w * correction;
    p2->pos -= p2->w * correction;
}

void reset_distance_constraints_lambdas(
    DistanceConstraintStorage &dc)
{
    for (size_t i = 0; i < dc.size(); ++i)
        dc.at(i)->lambda = 0.0f;
}
} // namespace xpbd
