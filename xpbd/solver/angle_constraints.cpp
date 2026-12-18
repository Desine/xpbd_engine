#include "angle_constraints.hpp"
#include "xpbd/core/particle.hpp"
#include "xpbd/core/constraints.hpp"
#include "xpbd/core/storage/component_storage.hpp"
#include "xpbd/utils.hpp"

#include <cmath>

namespace xpbd
{
void solve_angle_constraints(
    ParticleStorage &p,
    AngleConstraintStorage &ac,
    float dt)
{
    for (size_t i = 0; i < ac.size(); ++i)
        solve_angle_constraint(p, *ac.at(i), dt);
}

void solve_angle_constraint(
    ParticleStorage &p,
    AngleConstraint &ac,
    float dt)
{
    Particle *particle1 = p.get(ac.id1);
    Particle *particle2 = p.get(ac.id2);
    Particle *particle3 = p.get(ac.id3);
    Particle *particle4 = p.get(ac.id4);

    if (!particle1 || !particle2 ||
        !particle3 || !particle4)
        return;

    glm::vec2 dir1 = particle2->pos - particle1->pos;
    glm::vec2 dir2 = particle4->pos - particle3->pos;

    float len1_sq = glm::dot(dir1, dir1);
    float len2_sq = glm::dot(dir2, dir2);

    if (len1_sq < 1e-6f || len2_sq < 1e-6f)
        return;

    constexpr float TWO_PI = M_PI * 2.0f;

    float angle_rad = Utils::relative_angle_rad(dir1, dir2);

    if (angle_rad < 0.0f)
        angle_rad += TWO_PI;

    float min_angle = std::fmod(ac.min_angle_rad, TWO_PI);
    float max_angle = std::fmod(ac.max_angle_rad, TWO_PI);

    if (min_angle < 0.0f)
        min_angle += TWO_PI;

    if (max_angle < 0.0f)
        max_angle += TWO_PI;

    bool inside;

    if (min_angle <= max_angle)
        inside = angle_rad >= min_angle && angle_rad <= max_angle;
    else
        inside = angle_rad >= min_angle || angle_rad <= max_angle;

    if (inside)
    {
        ac.lambda = 0.0f;
        return;
    }

    float diffMin = Utils::signed_angle_diff(angle_rad, min_angle);
    float diffMax = Utils::signed_angle_diff(angle_rad, max_angle);

    float C;

    if (std::abs(diffMin) < std::abs(diffMax))
        C = diffMin;
    else
        C = diffMax;

    glm::vec2 grad1 = Utils::perp_ccw(dir1) / len1_sq;
    glm::vec2 grad2 = Utils::perp_ccw(dir2) / len2_sq;

    float w1 = particle1->w;
    float w2 = particle2->w;
    float w3 = particle3->w;
    float w4 = particle4->w;

    float alphaTilde = ac.compliance / (dt * dt);

    float denom =
        (w1 + w2) * glm::dot(grad1, grad1) +
        (w3 + w4) * glm::dot(grad2, grad2) +
        alphaTilde;

    if (denom < 1e-6f)
        return;

    float delta_lambda =
        (-C - alphaTilde * ac.lambda) / denom;

    ac.lambda += delta_lambda;

    particle1->pos += w1 * grad1 * delta_lambda;
    particle2->pos -= w2 * grad1 * delta_lambda;
    particle3->pos -= w3 * grad2 * delta_lambda;
    particle4->pos += w4 * grad2 * delta_lambda;
}

void reset_angle_constraints_lambdas(
    AngleConstraintStorage &ac)
{
    for (size_t i = 0; i < ac.size(); ++i)
        ac.at(i)->lambda = 0.0f;
}
} // namespace xpbd
