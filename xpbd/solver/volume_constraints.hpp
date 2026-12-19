#pragma once
#include "xpbd/core/particle.hpp"
#include "xpbd/core/constraints.hpp"
#include "xpbd/core/storage/component_storage.hpp"

#include <vector>

namespace xpbd
{
float polygon_area(const ParticleStorage &storage, const std::vector<ParticleId> &ids);
void solve_volume_constraints(ParticleStorage &ps, VolumeConstraintStorage &vc, float inv_dt2);
void solve_volume_constraint(ParticleStorage &ps, VolumeConstraint &vc, float inv_dt2);
void reset_volume_constraints_lambdas(VolumeConstraintStorage &vc);
} // namespace xpbd