#include "angle_constraints.hpp"
#include "xpbd/core/particle.hpp"
#include "xpbd/core/constraints.hpp"
#include "xpbd/core/storage/component_storage.hpp"
#include "xpbd/utils.hpp"

#include <cmath>

namespace xpbd
{
void solve_angle_constraints(
    ParticleStorage &ps,
    AngleConstraintStorage &ac,
    float dt)
{
    for (size_t i = 0; i < ac.size(); ++i)
        solve_angle_constraint(ps, *ac.at(i), dt);
}

void solve_angle_constraint(
    ParticleStorage &ps,
    AngleConstraint &ac,
    float dt)
{
    Particle *p1 = ps.get(ac.id1);
    Particle *p2 = ps.get(ac.id2);
    Particle *p3 = ps.get(ac.id3);
    Particle *p4 = ps.get(ac.id4);

    glm::vec2 dir1 = p2->pos - p1->pos;
    glm::vec2 dir2 = p4->pos - p3->pos;

    float len_sq_1 = glm::dot(dir1, dir1);
    float len_sq_2 = glm::dot(dir2, dir2);

    if (len_sq_1 < 1e-6f || len_sq_2 < 1e-6f)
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

    float diff_min = Utils::signed_angle_diff(angle_rad, min_angle);
    float diff_max = Utils::signed_angle_diff(angle_rad, max_angle);

    float C;

    if (std::abs(diff_min) < std::abs(diff_max))
        C = diff_min;
    else
        C = diff_max;

    glm::vec2 grad1 = Utils::perp_ccw(dir1) / len_sq_1;
    glm::vec2 grad2 = Utils::perp_ccw(dir2) / len_sq_2;

    float alpha_tilde = ac.compliance / (dt * dt);

    float denom =
        (p1->w + p2->w) * glm::dot(grad1, grad1) +
        (p3->w + p4->w) * glm::dot(grad2, grad2) +
        alpha_tilde;

    if (denom < 1e-6f)
        return;

    float delta_lambda =
        (-C - alpha_tilde * ac.lambda) / denom;

    ac.lambda += delta_lambda;

    p1->pos += p1->w * grad1 * delta_lambda;
    p2->pos -= p2->w * grad1 * delta_lambda;
    p3->pos -= p3->w * grad2 * delta_lambda;
    p4->pos += p4->w * grad2 * delta_lambda;
}

void reset_angle_constraints_lambdas(
    AngleConstraintStorage &ac)
{
    for (size_t i = 0; i < ac.size(); ++i)
        ac.at(i)->lambda = 0.0f;
}
} // namespace xpbd
