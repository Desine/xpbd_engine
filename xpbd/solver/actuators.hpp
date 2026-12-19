#pragma once
#include "xpbd/core/particle.hpp"
#include "xpbd/core/actuators.hpp"
#include "xpbd/core/storage/component_storage.hpp"

namespace xpbd
{
bool get_angular_data(const ParticleStorage &pss, ParticleId id1, ParticleId id2, ParticleId id3, ParticleId id4, AngularData &data);
bool get_angular_data(const ParticleStorage &pss, const AngularServo& servo, AngularData &data);
bool get_angular_data(const ParticleStorage &pss, const AngularMotor& motor, AngularData &data);
void apply_angular_velocity_correction(ParticleStorage &pss, ParticleId id1, ParticleId id2, ParticleId id3, ParticleId id4, float deltaL);
void apply_torque(ParticleStorage &pss, ParticleId id1, ParticleId id2, ParticleId id3, ParticleId id4, float torque, float dt);
void solve_angular_motor(ParticleStorage &pss, const AngularMotor &motor, float dt);
void solve_angular_servo(ParticleStorage &pss, const AngularServo &servo, float dt);
} // namespace xpbd