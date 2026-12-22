#include "scene.hpp"
#include "sol/resolve.hpp"
#include "storage/handles.hpp"
#include <cstddef>
#define SOL_ALL_SAFETIES_ON 1
#include "sol/sol.hpp"
#include <filesystem>
#include <format>
#include <print>
#include <stdexcept>
#include <vector>

namespace xpbd
{
namespace
{
struct Ctx;

static thread_local sol::state lua;
static thread_local bool lua_initialized = false;
std::unordered_map<std::string, std::filesystem::file_time_type> file_timestamps;

sol::table spawn_impl(Scene &scene, const std::string &file, glm::vec2 pos, std::string name, EntityId parent_id);

struct Ctx
{
    Scene &scene;
    EntityId id;
    glm::vec2 origin;

    Entity *ent() const
    {
        return scene.entity_storage.get(id);
    }

    template <typename T>
    static std::vector<T> to_vec(const sol::table &t)
    {
        if (!t.valid() || t.get_type() != sol::type::table)
            return {};

        std::vector<T> v(t.size());
        for (size_t i = 0; i < v.size(); ++i)
            v[i] = t[i + 1].get<T>();
        return v;
    }

    template <typename Vec, typename Id>
    static void push_unique(Vec &vec, Id id)
    {
        if (std::find(vec.begin(), vec.end(), id) == vec.end())
            vec.push_back(id);
    }

    sol::table spawn(const std::string &file_name, glm::vec2 offset = {}, std::string entity_name = {})
    {
        sol::table exports = spawn_impl(scene, file_name, origin + offset, std::move(entity_name), id);
        ent()->children_ids.push_back(exports["entity_id"].get<EntityId>());
        return exports;
    }

    ParticleId add_particle(glm::vec2 pos, float mass, std::string name = {}, glm::vec2 vel = {})
    {
        ParticleId id = scene.add_particle(origin + pos, mass, vel);
        scene.particle_storage.set_name(id, name.empty() ? std::to_string(ent()->particles_ids.size()) : name);
        ent()->particles_ids.push_back(id);
        return id;
    }

    DistanceConstraintId add_distance_constraint(ParticleId p1, ParticleId p2, float compliance, float min_dist = -1.f, float max_dist = -1.f)
    {
        DistanceConstraintId id = (min_dist < 0.f)
                                      ? scene.add_distance_constraint(p1, p2, compliance)
                                      : scene.add_distance_constraint(p1, p2, compliance, min_dist, max_dist < 0.f ? min_dist : max_dist);
        ent()->distance_constraint_ids.push_back(id);
        return id;
    }

    RailConstraintId add_rail_constraint(ParticleId point_id, ParticleId edge1_id, ParticleId edge2_id, float compliance_along, float compliance_perp, bool clamped = true, float end_offset = 0.0f)
    {
        RailConstraintId id = scene.add_rail_constraint(point_id, edge1_id, edge2_id, compliance_along, compliance_perp, clamped, end_offset);
        ent()->rail_constraint_ids.push_back(id);
        return id;
    }

    AngleConstraintId add_angle_constraint(ParticleId p1, ParticleId p2, ParticleId p3, ParticleId p4, float compliance, float min_deg = 1e9f, float max_deg = 1e9f)
    {
        AngleConstraintId id = (min_deg > 1e8f)
                                   ? scene.add_angle_constraint(p1, p2, p3, p4, compliance)
                                   : scene.add_angle_constraint(p1, p2, p3, p4, compliance, glm::radians(min_deg), glm::radians(max_deg > 1e8f ? min_deg : max_deg));
        ent()->angle_constraint_ids.push_back(id);
        return id;
    }

    VolumeConstraintId add_volume_constraint(const sol::table &indices, float compliance, float rest_pressure = 1.f)
    {
        VolumeConstraintId id = scene.add_volume_constraint(to_vec<ParticleId>(indices), compliance, rest_pressure);
        ent()->volume_constraint_ids.push_back(id);
        return id;
    }

    PolygonColliderId add_polygon_collider(const sol::table &indices, float static_friction, float kinetic_friction, float compliance, uint32_t layer, uint32_t mask)
    {
        PolygonColliderId id = scene.add_polygon_collider(to_vec<ParticleId>(indices), static_friction, kinetic_friction, compliance, layer, mask);
        ent()->polygon_collider_ids.push_back(id);
        return id;
    }

    PointsColliderId add_points_collider(const sol::table &indices, float static_friction, float kinetic_friction, float compliance, uint32_t layer, uint32_t mask)
    {
        PointsColliderId id = scene.add_points_collider(to_vec<ParticleId>(indices), static_friction, kinetic_friction, compliance, layer, mask);
        ent()->points_collider_ids.push_back(id);
        return id;
    }

    AngularMotorId add_angular_motor(ParticleId p1, ParticleId p2, ParticleId p3, ParticleId p4, float target_rpm, float max_torque)
    {
        AngularMotorId id = scene.add_angular_motor(p1, p2, p3, p4, target_rpm, max_torque);
        ent()->angular_motor_ids.push_back(id);
        return id;
    }

    AngularServoId add_angular_servo(ParticleId p1, ParticleId p2, ParticleId p3, ParticleId p4, float target_angle_deg, float kp, float kd, float max_torque)
    {
        AngularServoId id = scene.add_angular_servo(p1, p2, p3, p4, glm::radians(target_angle_deg), kp, kd, max_torque);
        ent()->angular_servo_ids.push_back(id);
        return id;
    }

    void ignore_collision(PolygonColliderId poly_a, PolygonColliderId poly_b)
    {
        if (poly_a == poly_b) return;

        if (auto *a = scene.polygon_collider_storage.get(poly_a))
            push_unique(a->culling_polygon_ids, poly_b);
        if (auto *b = scene.polygon_collider_storage.get(poly_b))
            push_unique(b->culling_polygon_ids, poly_a);
    }

    void ignore_collision(PointsColliderId points, PolygonColliderId poly)
    {
        if (auto *pt = scene.points_collider_storage.get(points))
            push_unique(pt->culling_polygon_ids, poly);
        if (auto *pl = scene.polygon_collider_storage.get(poly))
            push_unique(pl->culling_points_ids, points);
    }

    void ignore_collision(PolygonColliderId poly, PointsColliderId points)
    {
        ignore_collision(points, poly);
    }
};

sol::table spawn_impl(Scene &scene, const std::string &file_name, glm::vec2 pos, std::string entity_name, EntityId parent_id)
{
    const auto file_path = std::filesystem::current_path() / "assets/entities" / (file_name + ".lua");
    std::error_code ec;
    auto current_time = std::filesystem::last_write_time(file_path, ec);

    if (!ec)
    {
        auto it = file_timestamps.find(file_name);
        if (it != file_timestamps.end() && it->second != current_time)
        {
            sol::table loaded = lua["package"]["loaded"];
            for (const auto &[mod_name, _] : file_timestamps)
                loaded[mod_name] = sol::lua_nil;
            file_timestamps.clear();
        }
        file_timestamps[file_name] = current_time;
    }

    sol::protected_function require = lua["require"];
    sol::protected_function_result require_result = require(file_name);
    if (!require_result.valid())
    {
        sol::error e = require_result;
        throw std::runtime_error(e.what());
    }

    sol::table mod = require_result.get<sol::table>();
    sol::protected_function build_fn = mod["build"];
    if (!build_fn.valid())
        throw std::runtime_error(std::format("Module '{}' has no build(e) function", file_name));

    EntityId entity_id = scene.add_entity();
    scene.entity_storage.get(entity_id)->parent_id = parent_id;

    if (entity_name.empty())
        entity_name = mod.get_or("name", file_name);
    scene.entity_storage.set_name(entity_id, entity_name);

    sol::protected_function_result build_res = build_fn(Ctx{scene, entity_id, pos});
    if (!build_res.valid())
    {
        sol::error e = build_res;
        throw std::runtime_error(e.what());
    }

    sol::object ret = build_res.get<sol::object>();
    sol::table exports = ret.is<sol::table>() ? ret.as<sol::table>() : lua.create_table();
    exports["entity_id"] = entity_id;
    return exports;
}
} // namespace

void init_lua()
{
    if (lua_initialized) return;
    lua_initialized = true;

    lua.open_libraries(sol::lib::base, sol::lib::math, sol::lib::table, sol::lib::package);
    const auto dir = (std::filesystem::current_path() / "assets/entities").generic_string();
    lua["package"]["path"] = std::format("{}/?.lua", dir);
    lua["package"]["cpath"] = "";

    lua.new_usertype<glm::vec2>("vec2",
                                sol::constructors<glm::vec2(), glm::vec2(float, float)>(),
                                "x", &glm::vec2::x,
                                "y", &glm::vec2::y);
    lua.new_usertype<ParticleId>("ParticleId");
    lua.new_usertype<EntityId>("EntityId");
    lua.new_usertype<PolygonColliderId>("PolygonColliderId");
    lua.new_usertype<PointsColliderId>("PointsColliderId");

    auto ctx_type = lua.new_usertype<Ctx>("Ctx",
                                          "id", &Ctx::id);

    ctx_type["spawn"] = sol::overload(
        [](Ctx &c, const std::string &file_name)
        { return c.spawn(file_name); },
        [](Ctx &c, const std::string &file_name, glm::vec2 offset)
        { return c.spawn(file_name, offset); },
        &Ctx::spawn);

    ctx_type["add_particle"] = sol::overload(
        [](Ctx &c, glm::vec2 pos, float m)
        { return c.add_particle(pos, m); },
        [](Ctx &c, glm::vec2 pos, float m, std::string n)
        { return c.add_particle(pos, m, std::move(n)); },
        &Ctx::add_particle);

    ctx_type["add_distance_constraint"] = sol::overload(
        [](Ctx &c, ParticleId a, ParticleId b, float comp)
        { return c.add_distance_constraint(a, b, comp); },
        [](Ctx &c, ParticleId a, ParticleId b, float comp, float d)
        { return c.add_distance_constraint(a, b, comp, d); },
        &Ctx::add_distance_constraint);

    ctx_type["add_rail_constraint"] = sol::overload(
        [](Ctx &c, ParticleId p, ParticleId e1, ParticleId e2, float ca, float cp)
        { return c.add_rail_constraint(p, e1, e2, ca, cp); },
        [](Ctx &c, ParticleId p, ParticleId e1, ParticleId e2, float ca, float cp, bool cl)
        { return c.add_rail_constraint(p, e1, e2, ca, cp, cl); },
        &Ctx::add_rail_constraint);

    ctx_type["add_angle_constraint"] = sol::overload(
        [](Ctx &c, ParticleId a, ParticleId b, ParticleId d, ParticleId e, float comp)
        { return c.add_angle_constraint(a, b, d, e, comp); },
        [](Ctx &c, ParticleId a, ParticleId b, ParticleId d, ParticleId e, float comp, float deg)
        { return c.add_angle_constraint(a, b, d, e, comp, deg); },
        &Ctx::add_angle_constraint);

    ctx_type["add_volume_constraint"] = sol::overload(
        [](Ctx &c, const sol::table &idx, float comp)
        { return c.add_volume_constraint(idx, comp); },
        &Ctx::add_volume_constraint);

    ctx_type["add_polygon_collider"] = &Ctx::add_polygon_collider;
    ctx_type["add_points_collider"] = &Ctx::add_points_collider;

    ctx_type["add_angular_motor"] = &Ctx::add_angular_motor;
    ctx_type["add_angular_servo"] = &Ctx::add_angular_servo;

    ctx_type["ignore_collision"] = sol::overload(
        sol::resolve<void(PolygonColliderId, PolygonColliderId)>(&Ctx::ignore_collision),
        sol::resolve<void(PointsColliderId, PolygonColliderId)>(&Ctx::ignore_collision),
        sol::resolve<void(PolygonColliderId, PointsColliderId)>(&Ctx::ignore_collision));
}

EntityId Scene::spawn_entity(const std::string &file_name, const glm::vec2 &position, std::string entity_name, EntityId parent_id)
{
    const std::string dir = std::filesystem::current_path().generic_string() + "/assets/entities";
    if (file_name.empty()) return {};

    if (!lua_initialized) init_lua();

    try
    {
        sol::table exports = spawn_impl(*this, file_name, position, std::move(entity_name), parent_id);
        return exports["entity_id"].get<EntityId>();
    }
    catch (const std::exception &e)
    {
        std::println("spawn_entity('{}') failed: {}", file_name, e.what());
        return {};
    }
}
} // namespace xpbd
