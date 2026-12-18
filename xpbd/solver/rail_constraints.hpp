#pragma once
#include "xpbd/core/particle.hpp"
#include "xpbd/core/constraints.hpp"
#include "xpbd/core/storage/component_storage.hpp"

#include <vector>

namespace xpbd
{
void solve_rail_constraints(RailConstraintStorage &rc, float dt);
void solve_rail_constraint(RailConstraint &rc, float dt);
void reset_rail_constraints_lambdas(RailConstraintStorage &rc);
} // namespace xpbd
