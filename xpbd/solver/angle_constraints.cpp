#include "angle_constraints.hpp"
#include "xpbd/core/particle.hpp"
#include "xpbd/core/constraints.hpp"
#include "xpbd/core/storage/component_storage.hpp"
#include "xpbd/utils.hpp"

#include <cmath>

namespace xpbd
{
void solve_angle_constraints(
    AngleConstraintStorage &ac,
    float dt)
{
    for (size_t i = 0; i < ac.size(); ++i)
        solve_angle_constraint(*ac.at(i), dt);
}

void solve_angle_constraint(
    AngleConstraint &ac,
    float dt)
{
    glm::vec2 dir1 = ac.p2_ref->pos - ac.p1_ref->pos;
    glm::vec2 dir2 = ac.p4_ref->pos - ac.p3_ref->pos;

    float len1_sq = glm::dot(dir1, dir1);
    float len2_sq = glm::dot(dir2, dir2);

    if (len1_sq < 1e-6f || len2_sq < 1e-6f)
        return;

    constexpr float TWO_PI = glm::two_pi<float>();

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

    float w1 = ac.p1_ref->w;
    float w2 = ac.p2_ref->w;
    float w3 = ac.p3_ref->w;
    float w4 = ac.p4_ref->w;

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

    ac.p1_ref->pos += w1 * grad1 * delta_lambda;
    ac.p2_ref->pos -= w2 * grad1 * delta_lambda;
    ac.p3_ref->pos -= w3 * grad2 * delta_lambda;
    ac.p4_ref->pos += w4 * grad2 * delta_lambda;
}

void reset_angle_constraints_lambdas(
    AngleConstraintStorage &ac)
{
    for (size_t i = 0; i < ac.size(); ++i)
        ac.at(i)->lambda = 0.0f;
}
} // namespace xpbd
