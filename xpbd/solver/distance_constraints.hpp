#pragma once
#include "xpbd/core/particle.hpp"
#include "xpbd/core/constraints.hpp"
#include "xpbd/core/storage/component_storage.hpp"

#include <vector>

namespace xpbd
{
void solve_distance_constraints(ParticleStorage &ps, DistanceConstraintStorage &dc, float inv_dt2);
void solve_distance_constraint(ParticleStorage &ps, DistanceConstraint &dc, float inv_dt2);
void reset_distance_constraints_lambdas(DistanceConstraintStorage &dc);
} // namespace xpbd