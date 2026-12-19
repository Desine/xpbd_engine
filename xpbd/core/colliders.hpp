#pragma once
#include "particle.hpp"
#include "storage/handles.hpp"
#include "xpbd/solver/spatial_hashing.hpp"

#include "glm/glm.hpp"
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
};
struct PolygonCache
{
    size_t positions_size = 0;
    std::vector<Particle *> particles;
    std::vector<glm::vec2> positions;
    std::vector<glm::vec2> edges;
    std::vector<float> edges_len2;
};

struct PointsPolygonCollision
{
    const std::vector<ParticleId> &points;
    const std::vector<ParticleId> &polygon;
    float static_friction;
    float kinetic_friction;
    float compliance;
    const AABB intersection;
    const PolygonCache &cache;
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