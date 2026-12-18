#include "distance_constraints.hpp"
#include "xpbd/core/particle.hpp"
#include "xpbd/core/constraints.hpp"
#include "xpbd/core/storage/component_storage.hpp"

namespace xpbd
{
void solve_distance_constraints(
    DistanceConstraintStorage &dc,
    float dt)
{
    for (size_t i = 0; i < dc.size(); ++i)
        solve_distance_constraint(*dc.at(i), dt);
}

void solve_distance_constraint(
    DistanceConstraint &dc,
    float dt)
{
    if (!dc.p1_ref || !dc.p2_ref)
        return;

    glm::vec2 &p1 = dc.p1_ref->pos;
    glm::vec2 &p2 = dc.p2_ref->pos;

    float w1 = dc.p1_ref->w;
    float w2 = dc.p2_ref->w;

    glm::vec2 delta = p1 - p2;
    float len = glm::length(delta);

    if (len < 1e-6f)
        return;

    float C = 0.0f;

    if (len < dc.min_dist)
        C = len - dc.min_dist;
    else if (len > dc.max_dist)
        C = len - dc.max_dist;
    else
    {
        dc.lambda = 0.0f;
        return;
    }

    glm::vec2 grad = delta / len;

    float alpha_tilde = dc.compliance / (dt * dt);
    float denom = w1 + w2 + alpha_tilde;

    if (denom < 1e-6f)
        return;

    float deltaLambda =
        (-C - alpha_tilde * dc.lambda) / denom;

    dc.lambda += deltaLambda;

    glm::vec2 correction = deltaLambda * grad;

    p1 += w1 * correction;
    p2 -= w2 * correction;
}

void reset_distance_constraints_lambdas(
    DistanceConstraintStorage &dc)
{
    for (size_t i = 0; i < dc.size(); ++i)
        dc.at(i)->lambda = 0.0f;
}
} // namespace xpbd
