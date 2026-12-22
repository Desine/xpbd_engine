#include "xpbd/xpbd.hpp"
#include "renderer.hpp"

#include "imgui.h"
#include "imgui-SFML.h"
#include <SFML/Graphics.hpp>

#include "glm/glm.hpp"
#include <cstddef>
#include <print>
#include <vector>
#include "tracy/Tracy.hpp"

void add_scene_to_draw(const xpbd::Scene &draw_scene, size_t times = 1)
{
    if (times < 1) times = 1;
    const float angle_step = 2.0f * float(M_PI) / times;
    const float thickness = 0.005f;
    const float circle_size = 0.03f;

    const xpbd::PointsCollider *pc;
    const xpbd::Particle *p1;
    const xpbd::Particle *p2;

    renderer::set_color(sf::Color::Red);

    for (size_t i = 0; i < draw_scene.particle_storage.size(); i++)
    {
        p1 = draw_scene.particle_storage.at(i);
        if (!p1) continue;
        for (size_t t = 0; t < times; ++t)
        {
            const glm::vec2 offset = thickness * glm::vec2(cosf(t * angle_step), sinf(t * angle_step));
            renderer::add_circle(p1->pos + offset, circle_size);
        }
    }

    for (size_t i = 0; i < draw_scene.distance_constraint_storage.size(); i++)
    {
        const xpbd::DistanceConstraint *dc = draw_scene.distance_constraint_storage.at(i);
        if (!dc) continue;

        p1 = draw_scene.particle_storage.get(dc->id1);
        p2 = draw_scene.particle_storage.get(dc->id2);
        if (!p1 || !p2) continue;
        for (size_t t = 0; t < times; ++t)
        {
            const glm::vec2 offset = thickness * glm::vec2(cosf(t * angle_step), sinf(t * angle_step));
            renderer::add_line(p1->pos + offset, p2->pos + offset);
        }
    }

    renderer::set_color(sf::Color::Green);

    for (size_t i = 0; i < draw_scene.polygon_collider_storage.size(); i++)
    {
        pc = draw_scene.polygon_collider_storage.at(i);
        if (!pc) continue;

        std::vector<glm::vec2> points;
        points.reserve(pc->indices.size());

        for (size_t t = 0; t < times; ++t)
        {
            const glm::vec2 offset = thickness * glm::vec2(cosf(t * angle_step), sinf(t * angle_step));

            for (auto id : pc->indices)
            {
                p1 = draw_scene.particle_storage.get(id);
                points.emplace_back(p1->pos + offset);
            }

            renderer::add_segmented_loop(points);
            points.clear();
        }
    }

    for (size_t i = 0; i < draw_scene.points_collider_storage.size(); i++)
    {
        pc = draw_scene.points_collider_storage.at(i);
        if (!pc) continue;

        for (auto id : pc->indices)
        {
            p1 = draw_scene.particle_storage.get(id);
            for (size_t t = 0; t < times; ++t)
            {
                const glm::vec2 offset = thickness * glm::vec2(cosf(t * angle_step), sinf(t * angle_step));
                renderer::add_circle(p1->pos + offset, circle_size);
            }
        }
    }
}

void show_perf_stats(float render_fps, float step_ms, float budget_ms)
{
    constexpr size_t n = 120;
    static float fps_hist[n] = {0.0f};
    static float load_hist[n] = {0.0f};
    static int write_pos = 0;
    static int display_offset = 0;
    static bool scroll = true;

    static float min_render_fps = std::numeric_limits<float>::max();
    static float max_step_ms = 0.0f;

    static float smooth_fps = 0.0f;
    static float smooth_step_ms = 0.0f;

    const float raw_load_pct = (budget_ms > 0.0f) ? (step_ms / budget_ms) * 100.0f : 0.0f;

    constexpr float alpha = 0.08f;
    if (smooth_fps == 0.0f)
    {
        smooth_fps = render_fps;
        smooth_step_ms = step_ms;
    }
    else
    {
        smooth_fps += alpha * (render_fps - smooth_fps);
        smooth_step_ms += alpha * (step_ms - smooth_step_ms);
    }

    write_pos = (write_pos + 1) % n;
    fps_hist[write_pos] = render_fps;
    load_hist[write_pos] = raw_load_pct;

    if (render_fps > 0.0f && render_fps < min_render_fps)
        min_render_fps = render_fps;

    if (step_ms > max_step_ms)
        max_step_ms = step_ms;

    if (scroll)
        display_offset = (write_pos + 1) % n;

    // Render
    ImGui::Text("Render: %.0f FPS (min: %.0f)", smooth_fps, min_render_fps);

    ImGui::PlotLines("##RenderFPS", fps_hist, static_cast<int>(n), display_offset,
                     "Render FPS", 0.0f, 140.0f, ImVec2(0, 80));

    // Physics
    ImGui::Text("Physics: %.1f/%.1fms", smooth_step_ms, budget_ms);
    ImGui::SameLine(0.0f, 4.0f);

    const float smooth_load_pct = (budget_ms > 0.0f) ? (smooth_step_ms / budget_ms) * 100.0f : 0.0f;
    if (smooth_load_pct > 100.0f)
        ImGui::TextColored(ImVec4(1.0f, 0.25f, 0.25f, 1.0f), "(%.0f%%)", smooth_load_pct);
    else
        ImGui::Text("(%.0f%%)", smooth_load_pct);

    ImGui::SameLine(0.0f, 4.0f);
    ImGui::Text("| peak: %.1fms", max_step_ms);
    ImGui::SameLine(0.0f, 0.0f);

    const float peak_load_pct = (budget_ms > 0.0f) ? (max_step_ms / budget_ms) * 100.0f : 0.0f;
    if (peak_load_pct > 100.0f)
        ImGui::TextColored(ImVec4(1.0f, 0.25f, 0.25f, 1.0f), "(%.0f%%)", peak_load_pct);
    else
        ImGui::Text("(%.0f%%)", peak_load_pct);

    const float max_plot_pct = std::max(100.0f, peak_load_pct);
    ImGui::PlotLines("##PhysicsLoad", load_hist, static_cast<int>(n), display_offset,
                     "Physics Load (%)", 0.0f, max_plot_pct, ImVec2(0, 80));

    // Controls
    if (ImGui::Button("Toggle scroll"))
        scroll = !scroll;

    ImGui::SameLine();
    if (ImGui::Button("Reset peaks"))
    {
        min_render_fps = std::numeric_limits<float>::max();
        max_step_ms = 0.0f;
    }

    ImGui::Separator();
}


void spawn_many(
    xpbd::World &world,
    glm::vec2 &pos,
    size_t amountX,
    size_t amountY,
    float spacingX,
    float spacingY,
    std::string name)
{

    for (size_t i = 0; i < amountX; ++i)
    {
        float x = pos.x - amountX * spacingX * 0.5 + spacingX * i;
        for (size_t j = 0; j < amountY; ++j)
        {
            float y = pos.y + spacingY * j;
            world.enqueue_command(xpbd::spawn_from_json_command(name, {x, y}));
        }
    }
}

int main()
{
    xpbd::World world;
    world.enqueue_command(xpbd::init_command());
    world.enqueue_command(xpbd::spawn_from_json_command("ground", {0, -3}));
    bool paused = world.update_state == xpbd::World::UpdateState::Paused;

    int draw_thickness = 10;
    int target_rpm = 0;
    xpbd::Scene draw_scene;

    renderer::setup_window();
    renderer::setup_view();
    renderer::setup_imgui();
    renderer::zoom(0.01f);
    renderer::window.setFramerateLimit(120);

    sf::Vector2i mouseDrag;
    sf::Clock clock;
    while (renderer::window.isOpen())
    {
        const float frame_dt = clock.restart().asSeconds();
        const float render_fps = (frame_dt > 0.0f) ? (1.0f / frame_dt) : 0.0f;

        while (const auto event = renderer::window.pollEvent())
        {
            ImGui::SFML::ProcessEvent(renderer::window, *event);

            if (event->is<sf::Event::Closed>())
                renderer::window.close();

            if (const auto resized = event->getIf<sf::Event::Resized>())
                renderer::resize(
                    resized->size.x,
                    resized->size.y);

            // camera
            sf::Vector2i mouseCurrent = sf::Mouse::getPosition(renderer::window);

            const sf::Vector2f delta =
                renderer::window.mapPixelToCoords(mouseCurrent) -
                renderer::window.mapPixelToCoords(mouseDrag);
            mouseDrag = mouseCurrent;
            if (sf::Mouse::isButtonPressed(sf::Mouse::Button::Right))
            {
                renderer::view.move(-delta);
                renderer::window.setView(renderer::view);
            }
            if (const auto scrolled = event->getIf<sf::Event::MouseWheelScrolled>())
                renderer::zoom(scrolled->delta > 0 ? 0.95 : 1.05);

            // keyboard
            if (const auto keyReleased = event->getIf<sf::Event::KeyReleased>())
            {
                // spawn
                sf::Vector2f worldPos = renderer::window.mapPixelToCoords(mouseCurrent);
                glm::vec2 position(worldPos.x, worldPos.y);
                if (keyReleased->code == sf::Keyboard::Key::Q)
                {
                    size_t amountX = 20;
                    size_t amountY = 20;
                    float spacingX = 3;
                    float spacingY = 2;
                    position = {0.0f, 10.0f};
                    spawn_many(world, position, amountX, amountY, spacingX, spacingY, "car");
                }
                if (keyReleased->code == sf::Keyboard::Key::W)
                {
                    size_t amountX = 5;
                    size_t amountY = 5;
                    float spacingX = 3;
                    float spacingY = 2;
                    spawn_many(world, position, amountX, amountY, spacingX, spacingY, "balloon");
                }
                if (keyReleased->code == sf::Keyboard::Key::Z)
                    world.enqueue_command(xpbd::spawn_from_json_command("wheel", position));
                if (keyReleased->code == sf::Keyboard::Key::C)
                {
                    size_t amountX = 10;
                    size_t amountY = 1;
                    float spacingX = 0.5f;
                    float spacingY = 1;
                    for (size_t i = 0; i < amountX; ++i)
                    {
                        float x = position.x - amountX * spacingX * 0.5 + spacingX * i;
                        for (size_t j = 0; j < amountY; ++j)
                        {
                            float y = position.y + spacingY * j;
                            const float radius = 0.15f;
                            const size_t segments = 6;
                            const float mass = 100;
                            const float compliance = 0.000001f;
                            world.enqueue_command(xpbd::spawn_polygon_command({x, y}, radius, segments, mass, compliance));
                        }
                    }
                }

                if (keyReleased->code == sf::Keyboard::Key::A)
                    world.enqueue_command(xpbd::spawn_from_json_command("car", position));
                if (keyReleased->code == sf::Keyboard::Key::S)
                    world.enqueue_command(xpbd::spawn_from_json_command("balloon", position));
                if (keyReleased->code == sf::Keyboard::Key::D)
                {
                    float radius = 0.15f;
                    size_t segments = 6;
                    float mass = 100;
                    float compliance = 0.000001f;
                    world.enqueue_command(xpbd::spawn_polygon_command(position, radius, segments, mass, compliance));
                }
                if (keyReleased->code == sf::Keyboard::Key::F)
                    world.enqueue_command(xpbd::spawn_from_json_command("person", position));

                // clear world
                if (keyReleased->code == sf::Keyboard::Key::R)
                {
                    world.enqueue_command(xpbd::init_command());
                    world.enqueue_command(xpbd::spawn_from_json_command("ground", {0, -3}));
                }
                // pause / resume
                if (keyReleased->code == sf::Keyboard::Key::Space)
                {
                    if (world.update_state == xpbd::World::UpdateState::Paused || world.update_state == xpbd::World::UpdateState::StepOnce)
                        world.resume_update();
                    else
                        world.pause_update();
                    paused = world.update_state == xpbd::World::UpdateState::Paused;
                }
                // remove_particle
                if (keyReleased->code == sf::Keyboard::Key::T)
                {
                    std::optional<xpbd::ParticleId> id = world.scene.particle_storage.handle_at(16);

                    if (id)
                        world.enqueue_command(xpbd::remove_particle_command{*id});
                }
                // remove entity
                if (keyReleased->code == sf::Keyboard::Key::Y)
                {
                    std::optional<xpbd::EntityId> id = world.scene.entity_storage.handle_at(1);

                    if (id)
                        world.enqueue_command(xpbd::remove_entity_command{*id, xpbd::EntityRemoveMode::Detach});
                }
                // print_entity_tree
                if (keyReleased->code == sf::Keyboard::Key::Tab)
                    world.scene.print_entity_tree();
            }
        }

        ImGui::NewFrame();
        ImGui::Begin("Main");

        const float step_ms = static_cast<float>(world.last_step_time.count() * 1000.0);
        const float budget_ms = static_cast<float>(world.delta_tick.count() * 1000.0);
        show_perf_stats(render_fps, step_ms, budget_ms);

        static bool draw = true;
        if (ImGui::Button(draw ? "turn off: draw" : "turn on: draw"))
            draw = !draw;
        static bool draw_thick = true;
        if (ImGui::Button(draw_thick ? "turn off: draw_thick" : "turn on: draw_thick"))
            draw_thick = !draw_thick;

        if (ImGui::Button(paused ? "Resume" : "Pause"))
        {
            paused ? world.resume_update() : world.pause_update();
            paused = !paused;
        }
        if (ImGui::Button("Step once"))
            world.step_once_update();
        ImGui::SliderInt("Draw thickness", &draw_thickness, 1, 10);
        if (ImGui::SliderInt("target_rpm", &target_rpm, -1, 1))
        {
            for (size_t i = 0; i < world.scene.angular_motor_storage.size(); ++i)
            {
                auto *motor = world.scene.angular_motor_storage.at(i);
                const auto id = world.scene.angular_motor_storage.handle_at(i);
                if (motor && id)
                    world.enqueue_command(xpbd::update_angular_motor_command(*id, target_rpm * 2000, motor->max_torque));
            }
        }

        ImGui::End();
        ImGui::EndFrame();

        renderer::window.clear();
        if (draw)
        {
            if (world.new_frame.exchange(false))
            {
                std::lock_guard<std::mutex> lk(world.draw_scene_mutex);
                if (draw_scene.topology_version != world.draw_scene.topology_version)
                    draw_scene = world.draw_scene;
                else
                    draw_scene.particle_storage.copy_data_from(world.draw_scene.particle_storage);
            }
            add_scene_to_draw(draw_scene, draw_thickness);
            renderer::draw();
        }

        ImGui::SFML::Render(renderer::window);
        renderer::window.display();
    }

    ImGui::SFML::Shutdown();
    renderer::window.close();
}