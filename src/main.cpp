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

void add_scene_to_draw(xpbd::Scene draw_scene, size_t times = 1)
{
    if (times < 1) times = 1;
    const float angleStep = 2.0f * float(M_PI) / times;
    const float thickness = 0.005f;
    const float circleSize = 0.03f;

    renderer::set_color(sf::Color::Red);

    for (size_t i = 0; i < draw_scene.particle_storage.size(); i++)
        if (xpbd::Particle *p = draw_scene.particle_storage.at(i))
            for (size_t t = 0; t < times; ++t)
            {
                const glm::vec2 offset = thickness * glm::vec2(cosf(t * angleStep), sinf(t * angleStep));
                renderer::add_circle(p->pos + offset, circleSize);
            }

    for (size_t i = 0; i < draw_scene.distance_constraint_storage.size(); i++)
    {
        xpbd::DistanceConstraint *dc = draw_scene.distance_constraint_storage.at(i);
        if (!dc) continue;

        xpbd::Particle *p1 = draw_scene.particle_storage.get(dc->id1);
        xpbd::Particle *p2 = draw_scene.particle_storage.get(dc->id2);
        if (p1 && p1)
            for (size_t t = 0; t < times; ++t)
            {
                const glm::vec2 offset = thickness * glm::vec2(cosf(t * angleStep), sinf(t * angleStep));
                renderer::add_line(p1->pos + offset, p2->pos + offset);
            }
    }

    renderer::set_color(sf::Color::Green);

    for (size_t i = 0; i < draw_scene.polygon_collider_storage.size(); i++)
    {
        xpbd::PointsCollider *pc = draw_scene.polygon_collider_storage.at(i);
        if (!pc) continue;

        std::vector<glm::vec2> points;
        points.reserve(pc->indices.size());

        for (size_t t = 0; t < times; ++t)
        {
            const glm::vec2 offset = thickness * glm::vec2(cosf(t * angleStep), sinf(t * angleStep));

            for (auto id : pc->indices)
                if (xpbd::Particle *p = draw_scene.particle_storage.get(id))
                    points.emplace_back(p->pos + offset);

            renderer::add_segmented_loop(points);
            points.clear();
        }
    }

    for (size_t i = 0; i < draw_scene.points_collider_storage.size(); i++)
    {
        xpbd::PointsCollider *pc = draw_scene.points_collider_storage.at(i);
        if (!pc) continue;

        for (auto id : pc->indices)
            if (xpbd::Particle *p = draw_scene.particle_storage.get(id))
                for (size_t t = 0; t < times; ++t)
                {
                    const glm::vec2 offset = thickness * glm::vec2(cosf(t * angleStep), sinf(t * angleStep));
                    renderer::add_circle(p->pos + offset, circleSize);
                }
    }
}

void ShowFpsGraph(float newFps)
{
    const size_t n = 120;
    static float hist[n] = {0};
    static int writePos = 0;
    static int displayOffset = 0;
    static bool scroll = true;
    static float min_fps = std::numeric_limits<float>::max();

    writePos = (writePos + 1) % n;
    hist[writePos] = newFps;

    if (newFps > 0.0f && newFps < min_fps)
        min_fps = newFps;

    if (scroll)
        displayOffset = (writePos + 1) % n;

    ImGui::PlotLines("FPS", hist, (int)n, displayOffset,
                     nullptr, 0.0f, 60.0f, ImVec2(0, 150));

    if (ImGui::Button("toggle fps scroll"))
        scroll = !scroll;

    ImGui::SameLine();
    if (ImGui::Button("reset min fps"))
        min_fps = std::numeric_limits<float>::max();

    if (min_fps < std::numeric_limits<float>::max())
        ImGui::Text("min fps: %.1f", min_fps);
    else
        ImGui::Text("min fps: -");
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
        // FrameMark;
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
                    std::optional<xpbd::ParticleId> id = world.scene.particle_storage.handle_at(6);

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

        float dt = world.last_step_time.count();
        float fps = (dt > 0.0f) ? (1.0f / dt) : 0.0f;
        ShowFpsGraph(fps);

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
            ZoneScoped;
            if (world.new_frame.exchange(false))
            {
                std::lock_guard<std::mutex> lk(world.draw_scene_mutex);
                std::swap(draw_scene, world.draw_scene);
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