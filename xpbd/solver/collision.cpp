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
void generate_collider_points_aabbs(
    std::vector<AABB> &out,
    const ParticleStorage &p,
    const PointsColliderStorage &points_collider)
{
    out.clear();
    out.reserve(points_collider.size());

    for (size_t i = 0; i < points_collider.size(); ++i)
    {
        const PointsCollider *c = points_collider.at(i);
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
            const Particle *particle = p.get(id);
            if (!particle)
                continue;

            const glm::vec2 &pos = particle->pos;

            if (pos.x < current.l)
                current.l = pos.x;
            if (pos.x > current.r)
                current.r = pos.x;
            if (pos.y < current.b)
                current.b = pos.y;
            if (pos.y > current.t)
                current.t = pos.y;
        }

        out.emplace_back(current);
    }
}

void generate_collider_points_aabbs(
    std::vector<AABB> &out,
    const ParticleStorage &p,
    const PolygonColliderStorage &polygon_collider)
{
    out.clear();
    out.reserve(polygon_collider.size());

    for (size_t i = 0; i < polygon_collider.size(); ++i)
    {
        const PointsCollider *c = polygon_collider.at(i);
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
            const Particle *particle = p.get(id);
            if (!particle)
                continue;

            const glm::vec2 &pos = particle->pos;

            if (pos.x < current.l)
                current.l = pos.x;
            if (pos.x > current.r)
                current.r = pos.x;
            if (pos.y < current.b)
                current.b = pos.y;
            if (pos.y > current.t)
                current.t = pos.y;
        }

        out.emplace_back(current);
    }
}

void add_point_edge_collision_constraints(
    World &world,
    const PointsPolygonCollision &collision)
{
    auto &pecc = world.pecc;
    auto &particles = world.scene.particle_storage;

    const auto &polygon_positions = collision.cache.positions;
    const auto &edges = collision.cache.edges;
    const auto &edges_len2 = collision.cache.edgesLen2;
    const size_t n = collision.cache.positions_size;

    if (n == 0 || collision.polygon.size() < n || collision.points.empty())
        return;

    std::vector<Particle *> polyParticles(n, nullptr);
    for (size_t i = 0; i < n; ++i)
    {
        polyParticles[i] = particles.get(collision.polygon[i]);
        if (!polyParticles[i])
            return;
    }

    pecc.reserve(pecc.size() + collision.points.size());

    for (ParticleId id : collision.points)
    {
        Particle *particle = particles.get(id);
        if (!particle)
            continue;

        const glm::vec2 &point = particle->pos;

        if (!collision.intersection.contains_point(point))
            continue;

        if (!Utils::point_in_polygon(point, polygon_positions))
            continue;

        float min_dist = std::numeric_limits<float>::max();
        size_t nearestEdge = 0;

        for (size_t i = 0; i < n; ++i)
        {
            if (edges_len2[i] < 1e-12f)
                continue;

            const glm::vec2 toPoint = point - polygon_positions[i];
            const float t = glm::clamp(glm::dot(toPoint, edges[i]) / edges_len2[i], 0.0f, 1.0f);
            const glm::vec2 closest = polygon_positions[i] + edges[i] * t;
            const glm::vec2 diff = point - closest;

            const float dist = glm::dot(diff, diff);
            if (dist < min_dist)
            {
                min_dist = dist;
                nearestEdge = i;
            }
        }

        pecc.emplace_back(PointEdgeCollisionConstraints{
            particle,
            polyParticles[nearestEdge],
            polyParticles[(nearestEdge + 1) % n],
            collision.static_friction,
            collision.kinetic_friction,
            collision.compliance,
            0.0f,
            0.0f});
    }
}

void solve_point_edge_collision_constraints(
    ParticleStorage & /*p*/,
    std::vector<PointEdgeCollisionConstraints> &pecc,
    float dt)
{
    const float inv_dt_sq = 1.0f / (dt * dt);

    for (auto &c : pecc)
    {
        if (!c.point || !c.edge1 || !c.edge2)
            continue;

        glm::vec2 &P = c.point->pos;
        const glm::vec2 &Pprev = c.point->prev;
        glm::vec2 &E0 = c.edge1->pos;
        glm::vec2 &E1 = c.edge2->pos;
        const glm::vec2 &E0prev = c.edge1->prev;
        const glm::vec2 &E1prev = c.edge2->prev;

        const float wp = c.point->w;
        const float we0 = c.edge1->w;
        const float we1 = c.edge2->w;

        const glm::vec2 edge = E1 - E0;
        const float edge_length_sq = glm::dot(edge, edge);
        if (edge_length_sq < 1e-6f)
            continue;

        c.t = glm::clamp(glm::dot(P - E0, edge) / edge_length_sq, 0.0f, 1.0f);
        const glm::vec2 closest = E0 + c.t * edge;
        c.n = P - closest;
        const float C = glm::length(c.n);
        if (C < 1e-6f)
            continue;
        c.n /= C;

        const float one_minus_t = 1.0f - c.t;
        const glm::vec2 grad_p = c.n;
        const glm::vec2 grad_e0 = -c.n * one_minus_t;
        const glm::vec2 grad_e1 = -c.n * c.t;

        c.w = wp + we0 * one_minus_t * one_minus_t + we1 * c.t * c.t;
        if (c.w < 1e-6f)
            continue;

        const float alpha = c.compliance * inv_dt_sq;
        const float delta_lambda_n = (-C - alpha * c.lambdaN) / (c.w + alpha);
        c.lambdaN += delta_lambda_n;

        P += wp * delta_lambda_n * grad_p;
        E0 += we0 * delta_lambda_n * grad_e0;
        E1 += we1 * delta_lambda_n * grad_e1;

        // Static friction
        const glm::vec2 tangent = Utils::perp_ccw_2d(c.n);
        const glm::vec2 dp = P - Pprev;
        const glm::vec2 de0 = E0 - E0prev;
        const glm::vec2 de1 = E1 - E1prev;

        const glm::vec2 edge_disp = de0 * one_minus_t + de1 * c.t;
        const glm::vec2 rel_disp = dp - edge_disp;
        const float Ct = glm::dot(rel_disp, tangent);
        float delta_lambda_t = -Ct / c.w;
        const float max_lambda_t = c.static_friction * std::fabs(c.lambdaN);
        const float old_lambda_ = c.lambda_t;

        c.lambda_t = glm::clamp(c.lambda_t + delta_lambda_t, -max_lambda_t, max_lambda_t);
        delta_lambda_t = c.lambda_t - old_lambda_;

        P += wp * delta_lambda_t * tangent;
        E0 -= we0 * one_minus_t * delta_lambda_t * tangent;
        E1 -= we1 * c.t * delta_lambda_t * tangent;
    }
}

void apply_point_edge_collision_constraints_kinetic_friction(
    ParticleStorage & /*p*/,
    const std::vector<PointEdgeCollisionConstraints> &pecc,
    float dt)
{
    const float inv_dt = 1.0f / dt;

    for (const auto &c : pecc)
    {
        if (!c.point || !c.edge1 || !c.edge2)
            continue;

        if (c.w < 1e-6f)
            continue;

        glm::vec2 &Vp = c.point->vel;
        glm::vec2 &Ve0 = c.edge1->vel;
        glm::vec2 &Ve1 = c.edge2->vel;

        const float wp = c.point->w;
        const float we0 = c.edge1->w;
        const float we1 = c.edge2->w;

        const float one_minus_t = 1.0f - c.t;
        const glm::vec2 edge_velocity = Ve0 * one_minus_t + Ve1 * c.t;
        const glm::vec2 rel_velocity = Vp - edge_velocity;

        const glm::vec2 vt = rel_velocity - glm::dot(rel_velocity, c.n) * c.n;
        const float vt_length = glm::length(vt);
        if (vt_length < 1e-6f)
            continue;

        const glm::vec2 tangent_velocity = vt / vt_length;
        const float max_impulse = c.kinetic_friction * std::fabs(c.lambdaN) * inv_dt;
        const float impulse = glm::min(vt_length / c.w, max_impulse);
        const glm::vec2 delta_v = -impulse * tangent_velocity;

        Vp += wp * delta_v;
        Ve0 -= we0 * one_minus_t * delta_v;
        Ve1 -= we1 * c.t * delta_v;
    }
}
} // namespace xpbd
