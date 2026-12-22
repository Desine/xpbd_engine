#pragma once
#include "xpbd/core/particle.hpp"
#include "xpbd/core/colliders.hpp"
#include "xpbd/core/storage/component_storage.hpp"
#include "xpbd/core/world.hpp"

#include <vector>

namespace xpbd
{
void prepare_colliders(std::vector<AABB> &out_polygon_aabbs, std::vector<PolygonCache> &out_polygon_caches, std::vector<AABB> &out_points_aabbs, std::vector<PointsCache> &out_points_caches, ParticleStorage &ps, const PolygonColliderStorage &polygon_storage, const PointsColliderStorage &points_storage, SpatialHashAABB *optional_spatial_hash);
void add_point_edge_collision_constraints(std::vector<PointEdgeCollisionConstraint> &out_pecc, const PointsPolygonCollision &collision);
void solve_point_edge_collision_constraints(std::vector<PointEdgeCollisionConstraint> &pecc, float inv_dt2);
void apply_point_edge_collision_constraints_kinetic_friction(std::vector<PointEdgeCollisionConstraint> &pecc, float inv_dt);
} // namespace xpbd
