#include "world.hpp"

#include "../solver/particle.hpp"
#include "../solver/distance_constraints.hpp"
#include "../solver/rail_constraints.hpp"
#include "../solver/angle_constraints.hpp"
#include "../solver/volume_constraints.hpp"
#include "../solver/actuators.hpp"
#include "../solver/collision.hpp"
#include "scene.hpp"

#include "tracy/Tracy.hpp"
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
        execute_enqueued_commands();
        {
            std::lock_guard<std::mutex> scene_lock(scene_mutex);
            std::lock_guard<std::mutex> draw_lock(draw_scene_mutex);
            if (draw_scene.topology_version != scene.topology_version)
                draw_scene = scene;
            else
                draw_scene.particle_storage.copy_data_from(scene.particle_storage);
            new_frame = true;
        }
        last_step_time = std::chrono::steady_clock::now() - start;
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

    const float dt = time_scale / tick_rate / substeps;
    const float inv_dt = 1.0f / dt;
    const float inv_dt2 = inv_dt * inv_dt;

    for (size_t sub = 0; sub < substeps; ++sub)
    {
        FrameMark;

        iterate(scene.particle_storage, dt, gravity, drag);

        reset_distance_constraints_lambdas(scene.distance_constraint_storage);
        reset_rail_constraints_lambdas(scene.rail_constraint_storage);
        reset_angle_constraints_lambdas(scene.angle_constraint_storage);
        reset_volume_constraints_lambdas(scene.volume_constraint_storage);

        {
            ZoneScopedNC("distance", tracy::Color::Red);
            solve_distance_constraints(scene.particle_storage, scene.distance_constraint_storage, inv_dt2);
        }
        solve_rail_constraints(scene.particle_storage, scene.rail_constraint_storage, inv_dt2);
        {
            ZoneScopedNC("angle", tracy::Color::Blue);
            solve_angle_constraints(scene.particle_storage, scene.angle_constraint_storage, inv_dt2);
        }
        solve_volume_constraints(scene.particle_storage, scene.volume_constraint_storage, inv_dt2);

        {
            ZoneScopedNC("broadphase_prep", tracy::Color::Pink);
            prepare_colliders(
                polygon_colliders_aabbs,
                polygon_caches,
                points_colliders_aabbs,
                points_caches,
                scene.particle_storage,
                scene.polygon_collider_storage,
                scene.points_collider_storage,
                use_spatial_hashing ? &spatial_hash_aabb : nullptr);
        }

        pecc.clear();
        auto add_collision = [&](const PointsCollider &points, const PointsCache &pts_cache, const AABB &points_aabb, size_t polygon_index)
        {
            const PointsCollider &polygon = *scene.polygon_collider_storage.at(polygon_index);
            const AABB intersection = points_aabb.get_intersection(polygon_colliders_aabbs[polygon_index]);

            PointsPolygonCollision collision{
                pts_cache,
                polygon_caches[polygon_index],
                0.5f * (points.static_friction + polygon.static_friction),
                0.5f * (points.kinetic_friction + polygon.kinetic_friction),
                0.5f * (points.compliance + polygon.compliance),
                intersection,
            };
            add_point_edge_collision_constraints(pecc, collision);
        };

        const size_t polygon_count = scene.polygon_collider_storage.size();
        const size_t points_сount = scene.points_collider_storage.size();
        for (size_t i = 0; i < polygon_count + points_сount; ++i)
        {
            const bool source_is_polygon = i < polygon_count;
            const PointsCollider &points = source_is_polygon
                                               ? *scene.polygon_collider_storage.at(i)
                                               : *scene.points_collider_storage.at(i - polygon_count);
            const PointsCache &points_cache = source_is_polygon
                                                  ? static_cast<const PointsCache &>(polygon_caches[i])
                                                  : points_caches[i - polygon_count];
            const AABB &points_aabb = source_is_polygon
                                          ? polygon_colliders_aabbs[i]
                                          : points_colliders_aabbs[i - polygon_count];

            if (use_spatial_hashing)
            {
                {
                    ZoneScopedNC("hash lookup", tracy::Color::Red);
                    spatial_hash_aabb.get_overlapping_aabb_indices(
                        overlapping_aabb_indices,
                        polygon_colliders_aabbs,
                        points_aabb,
                        points_cache.culled_polygon_indices);
                }

                {
                    ZoneScopedNC("add_collision", tracy::Color::Green);
                    for (size_t target : overlapping_aabb_indices)
                        add_collision(points, points_cache, points_aabb, target);
                }
            }
            else
            {
                const auto &culled = points_cache.culled_polygon_indices;
                for (size_t target = 0; target < polygon_count; ++target)
                {
                    if (source_is_polygon && i == target)
                        continue;
                    if (std::find(culled.begin(), culled.end(), target) != culled.end())
                        continue;
                    if (!points_aabb.collide(polygon_colliders_aabbs[target]))
                        continue;

                    add_collision(points, points_cache, points_aabb, target);
                }
            }
        }

        {
            ZoneScopedNC("pecc", tracy::Color::White);
            solve_point_edge_collision_constraints(pecc, inv_dt2);
        }

        update_velocities(scene.particle_storage, inv_dt);
        apply_point_edge_collision_constraints_kinetic_friction(pecc, inv_dt);

        for (size_t i = 0; i < scene.angular_motor_storage.size(); ++i)
            solve_angular_motor(scene.particle_storage, *scene.angular_motor_storage.at(i), dt);
        for (size_t i = 0; i < scene.angular_servo_storage.size(); ++i)
            solve_angular_servo(scene.particle_storage, *scene.angular_servo_storage.at(i), dt);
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
