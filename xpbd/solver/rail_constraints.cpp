#include "rail_constraints.hpp"
#include "xpbd/core/particle.hpp"
#include "xpbd/core/constraints.hpp"
#include "xpbd/core/storage/component_storage.hpp"

#include <vector>

namespace xpbd
{
void solve_rail_constraints(ParticleStorage &ps, RailConstraintStorage &rc, float dt)
{
    for (size_t i = 0; i < rc.size(); ++i)
        solve_rail_constraint(ps, *rc.at(i), dt);
}

void solve_rail_constraint(
    ParticleStorage &ps,
    RailConstraint &rc,
    float dt)
{
    Particle *particle = ps.get(rc.point_id);
    Particle *edge1 = ps.get(rc.edge1_id);
    Particle *edge2 = ps.get(rc.edge2_id);

    glm::vec2 &p = particle->pos;
    glm::vec2 &e1 = edge1->pos;
    glm::vec2 &e2 = edge2->pos;

    float w_p = particle->w;
    float w_e1 = edge1->w;
    float w_e2 = edge2->w;

    float inv_dt2 = 1.0f / (dt * dt);

    // 1. Перпендикулярное ограничение (удержание точки на линии ребра)
    glm::vec2 edge = e2 - e1;
    float edge_len = glm::length(edge);
    if (edge_len < 1e-6f)
        return;

    glm::vec2 tangent = edge / edge_len;
    glm::vec2 normal(-tangent.y, tangent.x);

    float proj = glm::dot(p - e1, tangent);
    float t = glm::clamp(proj / edge_len, 0.0f, 1.0f);

    float error_perp = glm::dot(p - e1, normal);

    glm::vec2 grad_perp_p = normal;
    glm::vec2 grad_perp_e1 = -(1.0f - t) * normal;
    glm::vec2 grad_perp_e2 = -t * normal;

    float alpha_perp = rc.compliance_perp * inv_dt2;
    float denom_perp = w_p + w_e1 * (1.0f - t) * (1.0f - t) + w_e2 * t * t + alpha_perp;

    if (denom_perp >= 1e-6f)
    {
        float delta_lambda_perp = (-error_perp - alpha_perp * rc.lambda_perp) / denom_perp;
        rc.lambda_perp += delta_lambda_perp;

        p += w_p * delta_lambda_perp * grad_perp_p;
        e1 += w_e1 * delta_lambda_perp * grad_perp_e1;
        e2 += w_e2 * delta_lambda_perp * grad_perp_e2;
    }

    // 2. Продольное ограничение (упоры на концах отрезка)
    if (!rc.clamped)
        return;

    edge = e2 - e1;
    edge_len = glm::length(edge);
    if (edge_len < 1e-6f)
        return;

    tangent = edge / edge_len;
    proj = glm::dot(p - e1, tangent);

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

    glm::vec2 grad_along_p = tangent;
    glm::vec2 grad_along_e1 = -(1.0f - t_target) * tangent;
    glm::vec2 grad_along_e2 = -t_target * tangent;

    float alpha_along = rc.compliance_along * inv_dt2;
    float denom_along = w_p + w_e1 * (1.0f - t_target) * (1.0f - t_target) + w_e2 * t_target * t_target + alpha_along;

    if (denom_along >= 1e-6f)
    {
        float delta_lambda_along = (-error_along - alpha_along * rc.lambda_along) / denom_along;
        rc.lambda_along += delta_lambda_along;

        p += w_p * delta_lambda_along * grad_along_p;
        e1 += w_e1 * delta_lambda_along * grad_along_e1;
        e2 += w_e2 * delta_lambda_along * grad_along_e2;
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
