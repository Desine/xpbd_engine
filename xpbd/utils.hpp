#pragma once
#include "core/particle.hpp"
#include "glm/glm.hpp"
#include "glm/gtc/constants.hpp"

namespace Utils
{

inline float cross(const glm::vec2 &a, const glm::vec2 &b)
{
    return a.x * b.y - a.y * b.x;
}
inline glm::vec2 perp_cw(const glm::vec2 &v)
{
    return glm::vec2(v.y, -v.x);
}
inline glm::vec2 perp_ccw(const glm::vec2 &v)
{
    return glm::vec2(-v.y, v.x);
}
inline float relative_angle_rad(glm::vec2 v1, glm::vec2 v2)
{
    return std::atan2(cross(v1, v2), glm::dot(v1, v2));
}
inline float oriented_angle(const glm::vec2 &a, const glm::vec2 &b)
{
    float angle = glm::acos(glm::clamp(glm::dot(glm::normalize(a), glm::normalize(b)), -1.0f, 1.0f));
    return (cross(a, b) < 0.0f) ? -angle : angle;
}
inline float signed_angle_diff(float a, float b)
{
    float d = a - b;
    if (d > M_PI)
        d -= glm::two_pi<float>();
    else if (d < -M_PI)
        d += glm::two_pi<float>();
    return d;
};
inline glm::mat2 rotation_matrix_rad(float angle_rad)
{
    float c = glm::cos(angle_rad);
    float s = glm::sin(angle_rad);
    return glm::mat2(c, -s, s, c);
}
inline glm::mat2 rotation_matrix_deg(float angle_deg)
{
    return rotation_matrix_rad(glm::radians(angle_deg));
}

inline bool point_in_polygon(
    const glm::vec2 &point,
    const std::vector<glm::vec2> &polygon)
{
    int windingNumber = 0;
    const size_t n = polygon.size();

    if (n == 0)
        return false;

    for (size_t i = 0, j = n - 1; i < n; j = i++)
    {
        const glm::vec2 &v1 = polygon[i];
        const glm::vec2 &v2 = polygon[j];
        float cross = Utils::cross(v2 - v1, point - v1);

        if (v1.y <= point.y)
        {
            if (v2.y > point.y && cross > 0)
                ++windingNumber;
        }
        else
        {
            if (v2.y <= point.y && cross < 0)
                --windingNumber;
        }
    }

    return windingNumber != 0;
}
inline bool particle_in_polygon(
    const xpbd::Particle *particle,
    const std::vector<xpbd::Particle *> polygon)
{
    const size_t n = polygon.size();

    if (!particle) return false;
    for (size_t i = 0; i < n; ++i)
        if (!polygon[i]) return false;

    const glm::vec2 &point = particle->pos;

    int windingNumber = 0;

    if (n == 0)
        return false;

    for (size_t i = 0, j = n - 1; i < n; j = i++)
    {
        const glm::vec2 &v1 = polygon[i]->pos;
        const glm::vec2 &v2 = polygon[j]->pos;
        float cross = Utils::cross(v2 - v1, point - v1);

        if (v1.y <= point.y)
        {
            if (v2.y > point.y && cross > 0)
                ++windingNumber;
        }
        else
        {
            if (v2.y <= point.y && cross < 0)
                --windingNumber;
        }
    }

    return windingNumber != 0;
}
} // namespace Utils