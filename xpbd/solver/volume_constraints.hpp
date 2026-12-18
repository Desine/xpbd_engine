#pragma once
#include "xpbd/core/particle.hpp"
#include "xpbd/core/constraints.hpp"
#include "xpbd/core/storage/component_storage.hpp"

#include <vector>

namespace xpbd
{
float polygon_area(const std::vector<Particle *> resf);
void solve_volume_constraints(VolumeConstraintStorage &vc, float dt);
void solve_volume_constraint(VolumeConstraint &vc, float dt);
void reset_volume_constraints_lambdas(VolumeConstraintStorage &vc);
} // namespace xpbd