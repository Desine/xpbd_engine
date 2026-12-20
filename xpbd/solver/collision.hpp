#pragma once
#include "xpbd/core/particle.hpp"
#include "xpbd/core/colliders.hpp"
#include "xpbd/core/storage/component_storage.hpp"
#include "xpbd/core/world.hpp"

#include <vector>

namespace xpbd
{
void prepare_points_colliders(std::vector<AABB> &out_aabbs, std::vector<PointsCache> &out_caches, ParticleStorage &ps, const PointsColliderStorage &cs);
void prepare_polygon_colliders(std::vector<AABB> &out_aabbs, std::vector<PolygonCache> &out_caches, SpatialHashAABB *optional_spatial_hash, ParticleStorage &ps, const PolygonColliderStorage &cs);
void add_point_edge_collision_constraints(std::vector<PointEdgeCollisionConstraint> &out_pecc, const PointsPolygonCollision &collision);
void solve_point_edge_collision_constraints(std::vector<PointEdgeCollisionConstraint> &pecc, float inv_dt2);
void apply_point_edge_collision_constraints_kinetic_friction(std::vector<PointEdgeCollisionConstraint> &pecc, float inv_dt);
} // namespace xpbd
