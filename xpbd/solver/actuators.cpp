#include "actuators.hpp"
#include "xpbd/core/particle.hpp"
#include "xpbd/core/actuators.hpp"
#include "xpbd/core/storage/component_storage.hpp"
#include "../utils.hpp"

#include "glm/glm.hpp"
#include <cmath>

namespace xpbd
{
bool get_angular_data(
    const ParticleStorage &ps,
    ParticleId id1, ParticleId id2,
    ParticleId id3, ParticleId id4,
    AngularData &data)
{
    const Particle *p1 = ps.get(id1);
    const Particle *p2 = ps.get(id2);
    const Particle *p3 = ps.get(id3);
    const Particle *p4 = ps.get(id4);

    if (!p1 || !p2 || !p3 || !p4)
        return false;

    glm::vec2 dir1 = p2->pos - p1->pos;
    glm::vec2 dir2 = p4->pos - p3->pos;

    float len_sq1 = glm::dot(dir1, dir1);
    float len_sq2 = glm::dot(dir2, dir2);

    if (len_sq1 < 1e-6f || len_sq2 < 1e-6f)
        return false;

    data.grad1 = Utils::perp_ccw(dir1) / len_sq1;
    data.grad2 = Utils::perp_ccw(dir2) / len_sq2;

    data.inv_i1 = (p1->w + p2->w) * glm::dot(data.grad1, data.grad1);
    data.inv_i2 = (p3->w + p4->w) * glm::dot(data.grad2, data.grad2);

    data.inv_i = data.inv_i1 + data.inv_i2;

    if (data.inv_i < 1e-6f)
        return false;

    data.angle_rad = Utils::relative_angle_rad(dir1, dir2);

    data.omega =
        glm::dot(p4->vel - p3->vel, data.grad2) -
        glm::dot(p2->vel - p1->vel, data.grad1);

    return true;
}
bool get_angular_data(const ParticleStorage &ps, const AngularServo &servo, AngularData &data)
{
    return get_angular_data(ps, servo.id1, servo.id2, servo.id3, servo.id4, data);
}
bool get_angular_data(const ParticleStorage &ps, const AngularMotor &motor, AngularData &data)
{
    return get_angular_data(ps, motor.id1, motor.id2, motor.id3, motor.id4, data);
}

void apply_angular_velocity_correction(
    ParticleStorage &ps,
    ParticleId id1, ParticleId id2,
    ParticleId id3, ParticleId id4,
    float deltaL)
{
    AngularData data;

    if (!get_angular_data(ps, id1, id2, id3, id4, data))
        return;

    Particle *p1 = ps.get(id1);
    Particle *p2 = ps.get(id2);
    Particle *p3 = ps.get(id3);
    Particle *p4 = ps.get(id4);

    if (!p1 || !p2 || !p3 || !p4)
        return;

    float lambda = deltaL / data.inv_i;

    glm::vec2 correction1 = data.grad1 * lambda;
    glm::vec2 correction2 = data.grad2 * lambda;

    p1->vel += p1->w * correction1;
    p2->vel -= p2->w * correction1;

    p3->vel -= p3->w * correction2;
    p4->vel += p4->w * correction2;
}

void apply_torque(
    ParticleStorage &ps,
    ParticleId id1, ParticleId id2,
    ParticleId id3, ParticleId id4,
    float torque,
    float dt)
{
    apply_angular_velocity_correction(
        ps, id1, id2, id3, id4,
        torque * dt);
}

void solve_angular_motor(
    ParticleStorage &ps,
    const AngularMotor &motor,
    float dt)
{
    AngularData data;

    if (!get_angular_data(
            ps,
            motor.id1, motor.id2,
            motor.id3, motor.id4,
            data))
        return;

    constexpr float RPM_TO_RAD = glm::two_pi<float>() / 60.0f;

    float targetOmega = motor.target_rpm * RPM_TO_RAD;

    float deltaOmega = targetOmega - data.omega;
    float deltaL = deltaOmega / data.inv_i;
    float maxImpulse = motor.max_torque * dt;

    deltaL = glm::clamp(
        deltaL,
        -maxImpulse,
        maxImpulse);

    apply_angular_velocity_correction(
        ps,
        motor.id1, motor.id2,
        motor.id3, motor.id4,
        deltaL);
}

void solve_angular_servo(
    ParticleStorage &ps,
    const AngularServo &servo,
    float dt)
{
    AngularData data;

    if (!get_angular_data(
            ps,
            servo.id1, servo.id2,
            servo.id3, servo.id4,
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
        ps,
        servo.id1, servo.id2,
        servo.id3, servo.id4,
        torque,
        dt);
}
} // namespace xpbd