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
    std::vector<glm::vec2> positions;
    size_t positions_size;
    std::vector<glm::vec2> edges;
    std::vector<float> edgesLen2;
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
struct PointEdgeCollisionConstraints
{
    Particle *point = nullptr;
    Particle *edge1 = nullptr;
    Particle *edge2 = nullptr;
    float static_friction = 0;
    float kinetic_friction = 0;
    float compliance = 0;
    float lambdaN = 0;
    float lambda_t = 0;
    float t = 0;
    glm::vec2 n{0, 0};
    float w = 0;
};
} // namespace xpbd