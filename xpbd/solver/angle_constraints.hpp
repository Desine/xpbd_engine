#pragma once
#include "xpbd/core/particle.hpp"
#include "xpbd/core/constraints.hpp"
#include "xpbd/core/storage/component_storage.hpp"

#include <vector>

namespace xpbd
{
void solve_angle_constraints(ParticleStorage &ps, AngleConstraintStorage &ac, float inv_dt2);
void solve_angle_constraint(ParticleStorage &ps, AngleConstraint &ac, float inv_dt2);
void reset_angle_constraints_lambdas(AngleConstraintStorage &ac);
} // namespace xpbd