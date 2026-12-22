#pragma once
#include "particle.hpp"
#include "storage/handles.hpp"
#include "xpbd/solver/spatial_hashing.hpp"

#include "glm/glm.hpp"
#include <cstdint>
#include <vector>

namespace xpbd
{
struct PointsCollider
{
    std::vector<ParticleId> indices;
    float static_friction;
    float kinetic_friction;
    float compliance;
    uint32_t layer;
    uint32_t mask;
    std::vector<PolygonColliderId> culling_polygon_ids;
    std::vector<PointsColliderId> culling_points_ids;
};

struct PointsCache
{
    size_t positions_size = 0;
    std::vector<Particle *> particles;
    std::vector<glm::vec2> positions;
    std::vector<uint32_t> culled_polygon_indices;
};
struct PolygonCache : PointsCache
{
    std::vector<glm::vec2> edges;
    std::vector<float> edges_len2;
};
struct PointsPolygonCollision
{
    const PointsCache &points_cache;
    const PolygonCache &polygon_cache;
    float static_friction;
    float kinetic_friction;
    float compliance;
    AABB intersection;
};
struct PointEdgeCollision
{
    Particle *point = nullptr;
    Particle *edge1 = nullptr;
    Particle *edge2 = nullptr;
};
struct PointEdgeCollisionConstraint
{
    Particle *point = nullptr;
    Particle *edge1 = nullptr;
    Particle *edge2 = nullptr;
    float static_friction = 0.0f;
    float kinetic_friction = 0.0f;
    float compliance = 0.0f;
    float lambda_n = 0.0f;
    float lambda_t = 0.0f;
    float t = 0.0f;
    glm::vec2 n{0.0f, 0.0f};
    float w = 0.0f;
};
} // namespace xpbd