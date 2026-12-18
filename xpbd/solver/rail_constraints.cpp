#include "rail_constraints.hpp"
#include "xpbd/core/particle.hpp"
#include "xpbd/core/constraints.hpp"
#include "xpbd/core/storage/component_storage.hpp"

#include <vector>

namespace xpbd
{
void solve_rail_constraints(ParticleStorage &p, RailConstraintStorage &rc, float dt)
{
    for (size_t i = 0; i < rc.size(); ++i)
        solve_rail_constraint(p, *rc.at(i), dt);
}

void solve_rail_constraint(
    ParticleStorage &p,
    RailConstraint &rc,
    float dt)
{
    Particle *point = p.get(rc.point_id);
    Particle *edge1 = p.get(rc.edge1_id);
    Particle *edge2 = p.get(rc.edge2_id);

    if (!point || !edge1 || !edge2)
        return;

    glm::vec2 &p0 = point->pos;
    glm::vec2 &p1 = edge1->pos;
    glm::vec2 &p2 = edge2->pos;

    float w0 = point->w;
    float w1 = edge1->w;
    float w2 = edge2->w;

    float inv_dt2 = 1.0f / (dt * dt);

    // 1. Перпендикулярное ограничение (удержание точки на линии ребра)
    glm::vec2 edge = p2 - p1;
    float edge_len = glm::length(edge);
    if (edge_len < 1e-6f)
        return;

    glm::vec2 tangent = edge / edge_len;
    glm::vec2 normal(-tangent.y, tangent.x);

    float proj = glm::dot(p0 - p1, tangent);
    float t = glm::clamp(proj / edge_len, 0.0f, 1.0f);

    float error_perp = glm::dot(p0 - p1, normal);

    glm::vec2 grad0_perp = normal;
    glm::vec2 grad1_perp = -(1.0f - t) * normal;
    glm::vec2 grad2_perp = -t * normal;

    float alpha_perp = rc.compliance_perp * inv_dt2;
    float denom_perp = w0 + w1 * (1.0f - t) * (1.0f - t) + w2 * t * t + alpha_perp;

    if (denom_perp >= 1e-6f)
    {
        float delta_lambda_perp = (-error_perp - alpha_perp * rc.lambda_perp) / denom_perp;
        rc.lambda_perp += delta_lambda_perp;

        p0 += w0 * delta_lambda_perp * grad0_perp;
        p1 += w1 * delta_lambda_perp * grad1_perp;
        p2 += w2 * delta_lambda_perp * grad2_perp;
    }

    // 2. Продольное ограничение (упоры на концах отрезка)
    if (!rc.clamped)
        return;

    edge = p2 - p1;
    edge_len = glm::length(edge);
    if (edge_len < 1e-6f)
        return;

    tangent = edge / edge_len;
    proj = glm::dot(p0 - p1, tangent);

    float min_proj = rc.end_offset;
    float max_proj = edge_len - rc.end_offset;
    float error_along = 0.0f;
    float target_proj = proj;

    if (min_proj > max_proj)
    {
        target_proj = 0.5f * edge_len;
        error_along = proj - target_proj;
    }
    else if (proj < min_proj)
    {
        target_proj = min_proj;
        error_along = proj - target_proj;
    }
    else if (proj > max_proj)
    {
        target_proj = max_proj;
        error_along = proj - target_proj;
    }
    else
    {
        rc.lambda_along = 0.0f;
        return;
    }

    float t_target = glm::clamp(target_proj / edge_len, 0.0f, 1.0f);

    glm::vec2 grad0_along = tangent;
    glm::vec2 grad1_along = -(1.0f - t_target) * tangent;
    glm::vec2 grad2_along = -t_target * tangent;

    float alpha_along = rc.compliance_along * inv_dt2;
    float denom_along = w0 + w1 * (1.0f - t_target) * (1.0f - t_target) + w2 * t_target * t_target + alpha_along;

    if (denom_along >= 1e-6f)
    {
        float delta_lambda_along = (-error_along - alpha_along * rc.lambda_along) / denom_along;
        rc.lambda_along += delta_lambda_along;

        p0 += w0 * delta_lambda_along * grad0_along;
        p1 += w1 * delta_lambda_along * grad1_along;
        p2 += w2 * delta_lambda_along * grad2_along;
    }
}




void reset_rail_constraints_lambdas(RailConstraintStorage &rc)
{
    for (size_t i = 0; i < rc.size(); ++i){
        rc.at(i)->lambda_along = 0.0f;
        rc.at(i)->lambda_perp = 0.0f;
    }
}
} // namespace xpbd
