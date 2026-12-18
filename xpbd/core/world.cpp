#include "world.hpp"

#include "../solver/particle.hpp"
#include "../solver/distance_constraints.hpp"
#include "../solver/rail_constraints.hpp"
#include "../solver/angle_constraints.hpp"
#include "../solver/volume_constraints.hpp"
#include "../solver/actuators.hpp"
#include "../solver/collision.hpp"
#include "scene.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <type_traits>
#include <utility>

namespace xpbd
{
World::World() : delta_tick(std::chrono::duration<double>(time_scale / tick_rate))
{
    update_thread = std::thread(&World::update_loop, this);
}

World::~World()
{
    stop_update();
    if (update_thread.joinable())
        update_thread.join();
}

void World::pause_update()
{
    std::lock_guard<std::mutex> lock(update_mutex);
    update_state = UpdateState::Paused;
    update_cv.notify_all();
}

void World::resume_update()
{
    std::lock_guard<std::mutex> lock(update_mutex);
    update_state = UpdateState::Running;
    next_update_time_point = std::chrono::steady_clock::now();
    update_cv.notify_all();
}

void World::step_once_update()
{
    std::lock_guard<std::mutex> lock(update_mutex);
    update_state = UpdateState::StepOnce;
    next_update_time_point = std::chrono::steady_clock::now();
    update_cv.notify_all();
}

void World::stop_update()
{
    {
        std::lock_guard<std::mutex> lock(update_mutex);
        update_state = UpdateState::Stopped;
    }
    update_cv.notify_all();
}

void World::update_loop()
{
    std::unique_lock<std::mutex> lock(update_mutex);
    next_update_time_point = std::chrono::steady_clock::now();

    while (update_state != UpdateState::Stopped)
    {
        update_cv.wait(lock, [this]
                       { return update_state == UpdateState::Running ||
                                update_state == UpdateState::StepOnce ||
                                update_state == UpdateState::Stopped; });
        if (update_state == UpdateState::Stopped)
            break;

        lock.unlock();
        const auto start = std::chrono::steady_clock::now();
        {
            std::lock_guard<std::mutex> lock(scene_mutex);
            step();
        }
        last_step_time = std::chrono::steady_clock::now() - start;
        {
            std::lock_guard<std::mutex> scene_lock(scene_mutex);
            std::lock_guard<std::mutex> draw_lock(draw_scene_mutex);
            draw_scene = scene;
            new_frame = true;
        }
        execute_enqueued_commands();

        lock.lock();
        if (update_state == UpdateState::StepOnce)
        {
            update_state = UpdateState::Paused;
            continue;
        }

        next_update_time_point += delta_tick;
        update_cv.wait_until(lock, next_update_time_point,
                             [this]
                             { return update_state != UpdateState::Running; });
    }
}

void World::step()
{
    if (substeps == 0 || tick_rate <= 0.0f)
        return;

    const float dt = 1.0f / tick_rate * time_scale / substeps;

    for (size_t sub = 0; sub < substeps; ++sub)
    {
        iterate(scene.particle_storage, dt, gravity, drag);
        reset_distance_constraints_lambdas(scene.distance_constraint_storage);
        reset_rail_constraints_lambdas(scene.rail_constraint_storage);
        reset_angle_constraints_lambdas(scene.angle_constraint_storage);
        reset_volume_constraints_lambdas(scene.volume_constraint_storage);

        solve_distance_constraints(scene.particle_storage, scene.distance_constraint_storage, dt);
        solve_rail_constraints(scene.particle_storage, scene.rail_constraint_storage, dt);
        solve_angle_constraints(scene.particle_storage, scene.angle_constraint_storage, dt);
        solve_volume_constraints(scene.particle_storage, scene.volume_constraint_storage, dt);

        generate_collider_points_aabbs(polygon_colliders_aabbs, scene.particle_storage, scene.polygon_collider_storage);
        generate_collider_points_aabbs(points_colliders_aabbs, scene.particle_storage, scene.points_collider_storage);

        const size_t polygonCount = scene.polygon_collider_storage.size();
        const size_t pointsCount = scene.points_collider_storage.size();

        if (use_spatial_hashing)
        {
            spatial_hash_aabb.clear();
            spatial_hash_aabb.prepare(polygonCount);
            for (size_t i = 0; i < polygonCount; ++i)
            {
                spatial_hash_aabb.add_aabb(polygon_colliders_aabbs[i], i);
            }
        }

        if (polygon_caches.capacity() < polygonCount)
            polygon_caches.resize(polygonCount * 2);
        for (size_t i = 0; i < polygonCount; ++i)
        {
            const auto *polygon = scene.polygon_collider_storage.at(i);
            auto &cache = polygon_caches[i];
            const size_t n = polygon->indices.size();
            cache.positions_size = n;
            cache.positions.resize(n);
            cache.edges.resize(n);
            cache.edges_len2.resize(n);
            for (size_t j = 0; j < n; ++j)
            {
                const auto *particle = scene.particle_storage.get(polygon->indices[j]);
                cache.positions[j] = particle ? particle->pos : glm::vec2(0.0f);
            }
            for (size_t j = 0, previous = n ? n - 1 : 0; j < n; previous = j++)
            {
                const glm::vec2 edge = cache.positions[j] - cache.positions[previous];
                cache.edges[previous] = edge;
                cache.edges_len2[previous] = glm::dot(edge, edge);
            }
        }

        pecc.clear();
        auto build_collision = [&](const PointsCollider &points, const AABB &points_aabb, size_t polygon_index)
        {
            const PointsCollider &polygon = *scene.polygon_collider_storage.at(polygon_index);
            const AABB &intersection = points_aabb.get_intersection(polygon_colliders_aabbs[polygon_index]);

            PointsPolygonCollision collision{
                points.indices,
                polygon.indices,
                0.5f * (points.static_friction + polygon.static_friction),
                0.5f * (points.kinetic_friction + polygon.kinetic_friction),
                0.5f * (points.compliance + polygon.compliance),
                intersection,
                polygon_caches[polygon_index],
            };
            add_point_edge_collision_constraints(*this, collision);
        };

        if (use_spatial_hashing)
        {
            static thread_local std::vector<size_t> overlapping_aabb_indices;

            for (size_t i = 0; i < polygonCount + pointsCount; ++i)
            {
                const bool source_is_polygon = i < polygonCount;
                const PointsCollider &points = source_is_polygon
                                                           ? *scene.polygon_collider_storage.at(i)
                                                           : *scene.points_collider_storage.at(i - polygonCount);
                const AABB &points_aabb = source_is_polygon
                                            ? polygon_colliders_aabbs[i]
                                            : points_colliders_aabbs[i - polygonCount];

                if (source_is_polygon)
                    spatial_hash_aabb.get_overlapping_aabb_indices(overlapping_aabb_indices, points_aabb, i);
                else
                    spatial_hash_aabb.get_overlapping_aabb_indices(overlapping_aabb_indices, points_aabb);

                for (size_t target : overlapping_aabb_indices)
                {
                    build_collision(points, points_aabb, target);
                }
            }
        }
        else
        {
            for (size_t i = 0; i < polygonCount + pointsCount; ++i)
            {
                const bool source_is_polygon = i < polygonCount;
                const PointsCollider points = source_is_polygon
                                                           ? *scene.polygon_collider_storage.at(i)
                                                           : *scene.points_collider_storage.at(i - polygonCount);
                const AABB &points_aabb = source_is_polygon
                                            ? polygon_colliders_aabbs[i]
                                            : points_colliders_aabbs[i - polygonCount];

                for (size_t target = 0; target < polygonCount; ++target)
                {
                    if (source_is_polygon && i == target)
                        continue;
                    if (!points_aabb.collide(polygon_colliders_aabbs[target]))
                        continue;

                    build_collision(points, points_aabb, target);
                }
            }
        }

        solve_point_edge_collision_constraints(scene.particle_storage, pecc, dt);
        update_velocities(scene.particle_storage, dt);
        apply_point_edge_collision_constraints_kinetic_friction(scene.particle_storage, pecc, dt);

        for (size_t i = 0; i < scene.angular_motor_storage.size(); ++i)
            solve_angularMotor(scene.particle_storage, *scene.angular_motor_storage.at(i), dt);
        for (size_t i = 0; i < scene.angular_servo_storage.size(); ++i)
            solve_angularServo(scene.particle_storage, *scene.angular_servo_storage.at(i), dt);
    }
}

void World::init()
{
    std::lock_guard<std::mutex> lock(scene_mutex);
    scene.clear();
}

void World::set_tick_rate(float rate)
{
    if (rate <= 0.0f)
        return;
    tick_rate = rate;
    delta_tick = std::chrono::duration<double>(time_scale / rate);
}

void World::spawn_from_json(const std::string &name, const glm::vec2 &position)
{
    std::lock_guard<std::mutex> lock(scene_mutex);
    scene.spawn_entity(name, position);
}

void World::spawn_polygon(glm::vec2 pos, float radius, size_t segments, float mass, float compliance)
{
    std::lock_guard<std::mutex> lock(scene_mutex);
    if (segments < 3)
        segments = 3;
    std::vector<ParticleId> ids;
    ids.reserve(segments);
    for (size_t i = 0; i < segments; ++i)
    {
        const float angle = 2.0f * 3.14159265358979323846f * float(i) / float(segments);
        ids.push_back(scene.add_particle(pos + radius * glm::vec2(std::cos(angle), std::sin(angle)), mass / float(segments)));
    }
    for (size_t i = 0; i < segments; ++i)
        scene.add_distance_constraint(ids[i], ids[(i + 1) % segments], compliance);
    scene.add_volume_constraint(ids, compliance);
    scene.add_polygon_collider(ids, 0.4f, 0.3f, 0.0f, 1, 1);
    // scene.add_points_collider(ids, 0.4f, 0.3f, 0.0f, 1, 1);
}

void World::enqueue_command(Command command)
{
    std::lock_guard<std::mutex> lock(command_queue_mutex);
    command_queue.push(std::move(command));
}

void World::execute_enqueued_commands()
{
    std::queue<Command> local;
    {
        std::lock_guard<std::mutex> lock(command_queue_mutex);
        std::swap(local, command_queue);
    }
    while (!local.empty())
    {
        Command command = std::move(local.front());
        local.pop();
        std::visit([this](const auto &arg)
                   {
                       using T = std::decay_t<decltype(arg)>;
                       if constexpr (std::is_same_v<T, init_command>)
                           init();
                       else if constexpr (std::is_same_v<T, set_tickRate_command>)
                           set_tick_rate(arg.tickRate);
                       else if constexpr (std::is_same_v<T, spawn_from_json_command>)
                           spawn_from_json(arg.name, arg.position);
                       else if constexpr (std::is_same_v<T, spawn_polygon_command>)
                           spawn_polygon(arg.pos, arg.radius, arg.segments, arg.mass, arg.compliance);
                       else if constexpr (std::is_same_v<T, remove_particle_command>)
                           scene.remove_particle(arg.id);
                       else if constexpr (std::is_same_v<T, remove_entity_command>)
                           scene.remove_entity(arg.id, arg.mode);
                       else if constexpr (std::is_same_v<T, update_angular_motor_command>)
                           scene.update_angular_motor(arg.id, arg.target_rpm, arg.max_torque);
                       //
                   },
                   command);
    }
}
} // namespace xpbd
