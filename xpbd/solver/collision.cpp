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
AABB compute_aabb_from_positions(const std::vector<glm::vec2> &positions, uint32_t layer, uint32_t mask) noexcept
{
    AABB current{
        std::numeric_limits<float>::max(),
        -std::numeric_limits<float>::max(),
        std::numeric_limits<float>::max(),
        -std::numeric_limits<float>::max(),
        layer,
        mask};

    for (const glm::vec2 &pos : positions)
    {
        current.l = std::min(current.l, pos.x);
        current.r = std::max(current.r, pos.x);
        current.b = std::min(current.b, pos.y);
        current.t = std::max(current.t, pos.y);
    }

    return current;
}
} // namespace

void prepare_polygon_colliders(
    std::vector<AABB> &out_aabbs,
    std::vector<PolygonCache> &out_caches,
    SpatialHashAABB *optional_spatial_hash,
    ParticleStorage &ps,
    const PolygonColliderStorage &polygon_storage)
{
    const size_t polygon_count = polygon_storage.size();
    out_aabbs.resize(polygon_count);
    if (out_caches.size() != polygon_count)
        out_caches.resize(polygon_count);

    if (optional_spatial_hash)
    {
        optional_spatial_hash->clear();
        optional_spatial_hash->prepare(polygon_count);
    }

    for (size_t i = 0; i < polygon_count; ++i)
    {
        const PointsCollider *polygon = polygon_storage.at(i);
        auto &cache = out_caches[i];
        const size_t n = polygon ? polygon->indices.size() : 0;

        cache.positions_size = n;
        cache.particles.resize(n);
        cache.positions.resize(n);
        cache.edges.resize(n);
        cache.edges_len2.resize(n);

        if (n == 0)
        {
            out_aabbs[i] = AABB{};
            continue;
        }

        for (size_t j = 0; j < n; ++j)
        {
            Particle *p = ps.get(polygon->indices[j]);
            cache.particles[j] = p;
            cache.positions[j] = p ? p->pos : glm::vec2{0.0f};
        }

        for (size_t j = 0; j < n; ++j)
        {
            const glm::vec2 edge = cache.positions[(j + 1) % n] - cache.positions[j];
            cache.edges[j] = edge;
            cache.edges_len2[j] = 1e-12f + glm::dot(edge, edge);
        }

        const AABB aabb = compute_aabb_from_positions(cache.positions, polygon->layer, polygon->mask);
        out_aabbs[i] = aabb;

        if (optional_spatial_hash)
            optional_spatial_hash->add_aabb(out_aabbs, i);
    }
}

void prepare_points_colliders(
    std::vector<AABB> &out_aabbs,
    std::vector<PointsCache> &out_caches,
    ParticleStorage &ps,
    const PointsColliderStorage &points_storage)
{
    const size_t points_count = points_storage.size();
    out_aabbs.resize(points_count);
    if (out_caches.size() != points_count)
        out_caches.resize(points_count);

    for (size_t i = 0; i < points_count; ++i)
    {
        const PointsCollider *collider = points_storage.at(i);
        auto &cache = out_caches[i];
        const size_t n = collider ? collider->indices.size() : 0;

        cache.positions_size = n;
        cache.particles.resize(n);
        cache.positions.resize(n);

        if (n == 0)
        {
            out_aabbs[i] = AABB{};
            continue;
        }

        for (size_t j = 0; j < n; ++j)
        {
            Particle *p = ps.get(collider->indices[j]);
            cache.particles[j] = p;
            cache.positions[j] = p ? p->pos : glm::vec2{0.0f};
        }

        out_aabbs[i] = compute_aabb_from_positions(cache.positions, collider->layer, collider->mask);
    }
}

void add_point_edge_collision_constraints(
    std::vector<PointEdgeCollisionConstraint> &out_pecc,
    const PointsPolygonCollision &collision)
{
    const auto &poly_cache = collision.polygon_cache;
    const auto &pts_cache = collision.points_cache;

    const size_t n = poly_cache.positions_size;
    const size_t m = pts_cache.positions_size;

    if (n == 0 || m == 0)
        return;

    const auto &polygon_positions = poly_cache.positions;
    const auto &edges = poly_cache.edges;
    const auto &edges_len2 = poly_cache.edges_len2;
    const auto &poly_particles = poly_cache.particles;

    const auto &point_positions = pts_cache.positions;
    const auto &point_particles = pts_cache.particles;

    out_pecc.reserve(out_pecc.size() + m);

    for (size_t k = 0; k < m; ++k)
    {
        Particle *particle = point_particles[k];
        if (!particle)
            continue;

        const glm::vec2 &point = point_positions[k];

        if (!collision.intersection.contains_point(point))
            continue;

        if (!Utils::point_in_polygon(point, polygon_positions))
            continue;

        float min_dist = std::numeric_limits<float>::max();
        size_t nearest_edge = 0;

        for (size_t i = 0; i < n; ++i)
        {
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
    float inv_dt2)
{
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
        const float edge_length_sq = 1e-6f + glm::dot(edge, edge);

        c.t = glm::clamp(glm::dot(p - e1, edge) / edge_length_sq, 0.0f, 1.0f);
        const glm::vec2 closest = e1 + c.t * edge;
        c.n = p - closest;
        const float C = 1e-6f + glm::length(c.n);
        c.n /= C;

        const float one_minus_t = 1.0f - c.t;
        const glm::vec2 grad_p = c.n;
        const glm::vec2 grad_e0 = -c.n * one_minus_t;
        const glm::vec2 grad_e1 = -c.n * c.t;

        c.w = 1e-6f + w_p + w_e1 * one_minus_t * one_minus_t + w_e2 * c.t * c.t;

        const float alpha = c.compliance * inv_dt2;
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
    float inv_dt)
{
    for (const auto &c : pecc)
    {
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
        const float vt_length = 1e-6f + glm::length(vt);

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
