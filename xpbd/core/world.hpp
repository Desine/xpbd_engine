#pragma once
#include "scene.hpp"
#include "commands.hpp"
#include "../solver/spatial_hashing.hpp"

#include <atomic>
#include <chrono>
#include <condition_variable>
#include <mutex>
#include <queue>
#include <thread>
#include <vector>

namespace xpbd
{
class World
{
public:
    size_t substeps = 10;
    size_t iterations = 1;
    glm::vec2 gravity = {0.0f, -9.8f};
    float drag = 1.0f;
    float time_scale = 1.0f;
    float tick_rate = 60.0f;
    std::chrono::duration<double> delta_tick;
    bool use_spatial_hashing = true;

    Scene scene;
    std::mutex scene_mutex;

    std::vector<AABB> polygon_colliders_aabbs;
    std::vector<AABB> points_colliders_aabbs;
    SpatialHashAABB spatial_hash_aabb{3.0f, 512, 16, 128};
    std::vector<PolygonCache> polygon_caches;
    std::vector<size_t> overlapping_aabb_ids;
    std::vector<Particle *> filtered_particles;
    std::vector<PointEdgeCollision> detections;
    std::vector<PointEdgeCollisionConstraints> pecc;

    Scene draw_scene;
    std::mutex draw_scene_mutex;
    std::atomic_bool new_frame{false};
    std::chrono::duration<double> last_step_time{};

    enum class UpdateState
    {
        Running,
        Paused,
        StepOnce,
        Stopped
    };
    std::thread update_thread;
    std::mutex update_mutex;
    std::condition_variable update_cv;
    UpdateState update_state = UpdateState::Running;
    std::chrono::time_point<std::chrono::steady_clock, std::chrono::duration<double>> next_update_time_point{};

    std::queue<Command> command_queue;
    std::mutex command_queue_mutex;

    World();
    ~World();
    World(const World &) = delete;
    World &operator=(const World &) = delete;

    void enqueue_command(Command command);
    void execute_enqueued_commands();
    void step();
    void update_loop();
    void pause_update();
    void resume_update();
    void step_once_update();
    void stop_update();
    void init();

private:
    void set_tick_rate(float rate);
    void spawn_from_json(const std::string &name, const glm::vec2 &position);
    void spawn_polygon(glm::vec2 pos, float radius, size_t segments, float mass, float compliance);
    Scene make_draw_snapshot() const;
};
} // namespace xpbd
