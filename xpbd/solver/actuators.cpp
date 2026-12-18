#include "actuators.hpp"
#include "xpbd/core/particle.hpp"
#include "xpbd/core/actuators.hpp"
#include "xpbd/core/storage/component_storage.hpp"
#include "../utils.hpp"

#include "glm/glm.hpp"
#include <cmath>

namespace xpbd
{
namespace
{
bool get_angular_data(
    const Particle *p1, const Particle *p2,
    const Particle *p3, const Particle *p4,
    AngularData &data)
{
    glm::vec2 dir1 = p2->pos - p1->pos;
    glm::vec2 dir2 = p4->pos - p3->pos;

    float len1Sq = glm::dot(dir1, dir1);
    float len2Sq = glm::dot(dir2, dir2);

    if (len1Sq < 1e-6f || len2Sq < 1e-6f)
        return false;

    data.grad1 = Utils::perp_ccw(dir1) / len1Sq;
    data.grad2 = Utils::perp_ccw(dir2) / len2Sq;

    data.invI1 = (p1->w + p2->w) * glm::dot(data.grad1, data.grad1);
    data.invI2 = (p3->w + p4->w) * glm::dot(data.grad2, data.grad2);

    data.invI = data.invI1 + data.invI2;

    if (data.invI < 1e-6f)
        return false;

    data.angle_rad = Utils::relative_angle_rad(dir1, dir2);

    data.omega =
        glm::dot(p4->vel - p3->vel, data.grad2) -
        glm::dot(p2->vel - p1->vel, data.grad1);

    return true;
}

void apply_angular_velocity_correction(
    Particle *p1, Particle *p2,
    Particle *p3, Particle *p4,
    float deltaL)
{
    AngularData data;

    if (!get_angular_data(p1, p2, p3, p4, data))
        return;

    float lambda = deltaL / data.invI;

    glm::vec2 correction1 = data.grad1 * lambda;
    glm::vec2 correction2 = data.grad2 * lambda;

    p1->vel += p1->w * correction1;
    p2->vel -= p2->w * correction1;

    p3->vel -= p3->w * correction2;
    p4->vel += p4->w * correction2;
}

void apply_torque(
    Particle *p1, Particle *p2,
    Particle *p3, Particle *p4,
    float torque,
    float dt)
{
    apply_angular_velocity_correction(
        p1, p2, p3, p4,
        torque * dt);
}
} // namespace

bool get_angular_data(ParticleStorage &particle_storage, ParticleId i1, ParticleId i2, ParticleId i3, ParticleId i4, AngularData &data)
{
    Particle *p1 = particle_storage.get(i1);
    Particle *p2 = particle_storage.get(i2);
    Particle *p3 = particle_storage.get(i3);
    Particle *p4 = particle_storage.get(i4);

    if (!p1 || !p2 || !p3 || !p4) return false;

    return get_angular_data(p1, p2, p3, p4, data);
}
void apply_angular_velocity_correction(ParticleStorage &particle_storage, ParticleId i1, ParticleId i2, ParticleId i3, ParticleId i4, float deltaL)
{
    Particle *p1 = particle_storage.get(i1);
    Particle *p2 = particle_storage.get(i2);
    Particle *p3 = particle_storage.get(i3);
    Particle *p4 = particle_storage.get(i4);

    if (!p1 || !p2 || !p3 || !p4) return;

    apply_angular_velocity_correction(p1, p2, p3, p4, deltaL);
}
void apply_torque(ParticleStorage &particle_storage, ParticleId i1, ParticleId i2, ParticleId i3, ParticleId i4, float torque, float dt)
{
    Particle *p1 = particle_storage.get(i1);
    Particle *p2 = particle_storage.get(i2);
    Particle *p3 = particle_storage.get(i3);
    Particle *p4 = particle_storage.get(i4);

    if (!p1 || !p2 || !p3 || !p4) return;

    apply_torque(p1, p2, p3, p4, torque, dt);
}

void solve_angular_motor(
    const AngularMotor &motor,
    float dt)
{
    AngularData data;

    if (!get_angular_data(
            motor.p1_ref, motor.p2_ref,
            motor.p3_ref, motor.p4_ref,
            data))
        return;

    constexpr float RPM_TO_RAD = glm::two_pi<float>() / 60.0f;

    float targetOmega = motor.target_rpm * RPM_TO_RAD;

    float deltaOmega = targetOmega - data.omega;
    float deltaL = deltaOmega / data.invI;
    float maxImpulse = motor.max_torque * dt;

    deltaL = glm::clamp(
        deltaL,
        -maxImpulse,
        maxImpulse);

    apply_angular_velocity_correction(
        motor.p1_ref, motor.p2_ref,
        motor.p3_ref, motor.p4_ref,
        deltaL);
}

void solve_angular_servo(
    const AngularServo &servo,
    float dt)
{
    AngularData data;

    if (!get_angular_data(
            servo.p1_ref, servo.p2_ref,
            servo.p3_ref, servo.p4_ref,
            data))
        return;

    float angleError = servo.target_angle_rad - data.angle_rad;

    angleError = std::atan2(
        std::sin(angleError),
        std::cos(angleError));

    float torque =
        servo.kp * angleError -
        servo.kd * data.omega;

    torque = glm::clamp(
        torque,
        -servo.max_torque,
        servo.max_torque);

    apply_torque(
        servo.p1_ref, servo.p2_ref,
        servo.p3_ref, servo.p4_ref,
        torque,
        dt);
}
} // namespace xpbd