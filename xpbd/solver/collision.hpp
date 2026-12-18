#pragma once
#include "xpbd/core/particle.hpp"
#include "xpbd/core/colliders.hpp"
#include "xpbd/core/storage/component_storage.hpp"
#include "xpbd/core/world.hpp"

#include <vector>

namespace xpbd
{
void generate_collider_points_aabbs(std::vector<AABB> &out, const ParticleStorage &p, const PointsColliderStorage &pointsCollider);
void generate_collider_points_aabbs(std::vector<AABB> &out, const ParticleStorage &p, const PolygonColliderStorage &polygonCollider);
void add_point_edge_collision_constraints(ParticleStorage &particle_storage, std::vector<PointEdgeCollisionConstraint> &out_pecc, const PointsPolygonCollision &collision);
void solve_point_edge_collision_constraints(std::vector<PointEdgeCollisionConstraint> &pecc, float dt);
void apply_point_edge_collision_constraints_kinetic_friction(std::vector<PointEdgeCollisionConstraint> &pecc, float dt);
} // namespace xpbd
