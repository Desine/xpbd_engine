#pragma once
#include "xpbd/core/particle.hpp"
#include "xpbd/core/actuators.hpp"
#include "xpbd/core/storage/component_storage.hpp"

namespace xpbd
{
bool get_angular_data(const ParticleStorage &particle_storage, ParticleId i1, ParticleId i2, ParticleId i3, ParticleId i4, AngularData &data);
void apply_angular_velocity_correction(ParticleStorage &particle_storage, ParticleId i1, ParticleId i2, ParticleId i3, ParticleId i4, float deltaL);
void apply_torque(ParticleStorage &particle_storage, ParticleId i1, ParticleId i2, ParticleId i3, ParticleId i4, float torque, float dt);
void solve_angular_motor(const AngularMotor &motor, float dt);
void solve_angular_servo(const AngularServo &servo, float dt);
} // namespace xpbd