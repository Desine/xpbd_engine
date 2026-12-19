#include "collision.hpp"
#include "xpbd/core/particle.hpp"
#include "xpbd/core/colliders.hpp"
#include "xpbd/core/storage/component_storage.hpp"
#include "../utils.hpp"

#include <vector>
#include <limits>
#include <cmath>

namespace xpbd
{

namespace
{
template <typename ColliderStorage>
void generate_collider_aabbs(
    std::vector<AABB> &out,
    const ParticleStorage &ps,
    const ColliderStorage &collider_storage)
{
    out.clear();
    out.reserve(collider_storage.size());

    for (size_t i = 0; i < collider_storage.size(); ++i)
    {
        const PointsCollider *c = collider_storage.at(i);
        if (!c)
            continue;

        AABB current;
        current.l = std::numeric_limits<float>::max();
        current.r = -std::numeric_limits<float>::max();
        current.b = std::numeric_limits<float>::max();
        current.t = -std::numeric_limits<float>::max();
        current.layer = c->layer;
        current.mask = c->mask;

        for (ParticleId id : c->indices)
        {
            const Particle *particle = ps.get(id);
            if (!particle)
                continue;

            const glm::vec2 &pos = particle->pos;

            current.l = std::min(current.l, pos.x);
            current.r = std::max(current.r, pos.x);
            current.b = std::min(current.b, pos.y);
            current.t = std::max(current.t, pos.y);
        }

        out.emplace_back(current);
    }
}
} // namespace

void generate_polygon_collider_aabbs(
    std::vector<AABB> &out,
    const ParticleStorage &ps,
    const PolygonColliderStorage &polygon_collider_storage)
{
    generate_collider_aabbs(out, ps, polygon_collider_storage);
}

void generate_points_collider_aabbs(
    std::vector<AABB> &out,
    const ParticleStorage &ps,
    const PointsColliderStorage &points_collider_storage)
{
    generate_collider_aabbs(out, ps, points_collider_storage);
}

void add_point_edge_collision_constraints(
    ParticleStorage &ps,
    std::vector<PointEdgeCollisionConstraint> &out_pecc,
    const PointsPolygonCollision &collision)
{
    const auto &cache = collision.cache;
    const size_t n = cache.positions_size;

    if (n == 0 || collision.points.empty())
        return;

    const auto &polygon_positions = cache.positions;
    const auto &edges = cache.edges;
    const auto &edges_len2 = cache.edges_len2;
    const auto &poly_particles = cache.particles;

    out_pecc.reserve(out_pecc.size() + collision.points.size());

    for (ParticleId id : collision.points)
    {
        Particle *particle = ps.get(id);
        const glm::vec2 &point = particle->pos;

        if (!collision.intersection.contains_point(point))
            continue;

        if (!Utils::point_in_polygon(point, polygon_positions))
            continue;

        float min_dist = std::numeric_limits<float>::max();
        size_t nearest_edge = 0;

        for (size_t i = 0; i < n; ++i)
        {
            if (edges_len2[i] < 1e-12f)
                continue;

            const glm::vec2 to_point = point - polygon_positions[i];
            const float t = glm::clamp(glm::dot(to_point, edges[i]) / edges_len2[i], 0.0f, 1.0f);
            const glm::vec2 closest = polygon_positions[i] + edges[i] * t;
            const glm::vec2 diff = point - closest;

            const float dist = glm::dot(diff, diff);
            if (dist < min_dist)
            {
                min_dist = dist;
                nearest_edge = i;
            }
        }

        out_pecc.emplace_back(PointEdgeCollisionConstraint{
            particle,
            poly_particles[nearest_edge],
            poly_particles[(nearest_edge + 1) % n],
            collision.static_friction,
            collision.kinetic_friction,
            collision.compliance,
            0.0f,
            0.0f});
    }
}

void solve_point_edge_collision_constraints(
    std::vector<PointEdgeCollisionConstraint> &pecc,
    float dt)
{
    const float inv_dt_sq = 1.0f / (dt * dt);

    for (auto &c : pecc)
    {
        glm::vec2 &p = c.point->pos;
        glm::vec2 &e1 = c.edge1->pos;
        glm::vec2 &e2 = c.edge2->pos;
        const glm::vec2 &prev_p = c.point->prev;
        const glm::vec2 &prev_e1 = c.edge1->prev;
        const glm::vec2 &prev_e2 = c.edge2->prev;

        const float w_p = c.point->w;
        const float w_e1 = c.edge1->w;
        const float w_e2 = c.edge2->w;

        const glm::vec2 edge = e2 - e1;
        const float edge_length_sq = glm::dot(edge, edge);
        if (edge_length_sq < 1e-6f)
            continue;

        c.t = glm::clamp(glm::dot(p - e1, edge) / edge_length_sq, 0.0f, 1.0f);
        const glm::vec2 closest = e1 + c.t * edge;
        c.n = p - closest;
        const float C = glm::length(c.n);
        if (C < 1e-6f)
            continue;
        c.n /= C;

        const float one_minus_t = 1.0f - c.t;
        const glm::vec2 grad_p = c.n;
        const glm::vec2 grad_e0 = -c.n * one_minus_t;
        const glm::vec2 grad_e1 = -c.n * c.t;

        c.w = w_p + w_e1 * one_minus_t * one_minus_t + w_e2 * c.t * c.t;
        if (c.w < 1e-6f)
            continue;

        const float alpha = c.compliance * inv_dt_sq;
        const float delta_lambda_n = (-C - alpha * c.lambda_n) / (c.w + alpha);
        c.lambda_n += delta_lambda_n;

        p += w_p * delta_lambda_n * grad_p;
        e1 += w_e1 * delta_lambda_n * grad_e0;
        e2 += w_e2 * delta_lambda_n * grad_e1;

        // Static friction
        const glm::vec2 tangent = Utils::perp_ccw(c.n);
        const glm::vec2 d_p = p - prev_p;
        const glm::vec2 d_e1 = e1 - prev_e1;
        const glm::vec2 d_e2 = e2 - prev_e2;

        const glm::vec2 edge_disp = d_e1 * one_minus_t + d_e2 * c.t;
        const glm::vec2 rel_disp = d_p - edge_disp;
        const float Ct = glm::dot(rel_disp, tangent);
        float delta_lambda_t = -Ct / c.w;
        const float max_lambda_t = c.static_friction * std::fabs(c.lambda_n);
        const float old_lambda_t = c.lambda_t;

        c.lambda_t = glm::clamp(c.lambda_t + delta_lambda_t, -max_lambda_t, max_lambda_t);
        delta_lambda_t = c.lambda_t - old_lambda_t;

        p += w_p * delta_lambda_t * tangent;
        e1 -= w_e1 * one_minus_t * delta_lambda_t * tangent;
        e2 -= w_e2 * c.t * delta_lambda_t * tangent;
    }
}

void apply_point_edge_collision_constraints_kinetic_friction(
    std::vector<PointEdgeCollisionConstraint> &pecc,
    float dt)
{
    const float inv_dt = 1.0f / dt;

    for (const auto &c : pecc)
    {
        if (c.w < 1e-6f)
            continue;

        glm::vec2 &v_p = c.point->vel;
        glm::vec2 &v_e1 = c.edge1->vel;
        glm::vec2 &v_e2 = c.edge2->vel;

        const float w_p = c.point->w;
        const float w_e1 = c.edge1->w;
        const float w_e2 = c.edge2->w;

        const float one_minus_t = 1.0f - c.t;
        const glm::vec2 v_edge = v_e1 * one_minus_t + v_e2 * c.t;
        const glm::vec2 v_rel = v_p - v_edge;

        const glm::vec2 vt = v_rel - glm::dot(v_rel, c.n) * c.n;
        const float vt_length = glm::length(vt);
        if (vt_length < 1e-6f)
            continue;

        const glm::vec2 tangent_velocity = vt / vt_length;
        const float max_impulse = c.kinetic_friction * std::fabs(c.lambda_n) * inv_dt;
        const float impulse = glm::min(vt_length / c.w, max_impulse);
        const glm::vec2 delta_v = -impulse * tangent_velocity;

        v_p += w_p * delta_v;
        v_e1 -= w_e1 * one_minus_t * delta_v;
        v_e2 -= w_e2 * c.t * delta_v;
    }
}
} // namespace xpbd
