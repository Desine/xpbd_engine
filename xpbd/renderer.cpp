#include "renderer.hpp"
#include "imgui.h"
#include <SFML/Graphics/PrimitiveType.hpp>
#include <SFML/Graphics/VertexArray.hpp>
#include <imgui-SFML.h>

namespace renderer
{
int width = 2000;
int height = 2000;
float scale = 1.0f;

sf::RenderWindow window;
sf::View view;
sf::Color color;

sf::VertexArray lines(sf::PrimitiveType::Lines);

void setup_window()
{
    window.create(sf::VideoMode({static_cast<unsigned int>(width), static_cast<unsigned int>(height)}), "xpbd_engine");
    window.setFramerateLimit(144);
}

void setup_view()
{
    view = window.getDefaultView();
    view.setSize(sf::Vector2f(width, -height));
    sf::Vector2f cameraCenter(0, 0);
    view.setCenter(cameraCenter);
    window.setView(view);
}

void zoom(float factor)
{
    scale *= factor;
    view.zoom(factor);
    window.setView(view);
}
void resize(float w, float h)
{
    width = w;
    height = h;
    view.setSize(sf::Vector2f(width, -height));
    view.zoom(scale);
    window.setView(view);
}

bool setup_imgui()
{
    if (!ImGui::SFML::Init(window))
        return false;

    ImGui::GetStyle().ScaleAllSizes(3.f);
    ImGui::GetIO().FontGlobalScale = 2.f;
    return true;
}
void set_color(sf::Color color)
{
    renderer::color = color;
}

void add_line(const glm::vec2 &from, const glm::vec2 &to)
{
    lines.append(sf::Vertex(sf::Vector2f(from.x, from.y), color));
    lines.append(sf::Vertex(sf::Vector2f(to.x, to.y), color));
}
void add_segmented_line(const std::vector<glm::vec2> &points)
{
    for (size_t d = 1; d < points.size(); d++)
        add_line(points[d], points[d - 1]);
}
void add_segmented_loop(const std::vector<glm::vec2> &points)
{
    std::vector<glm::vec2> loop = points;
    loop.push_back(points[0]);
    add_segmented_line(loop);
}
void add_circle(const glm::vec2 &pos, float radius)
{
    radius *= 0.707106781f;
    add_line({pos.x - radius, pos.y - radius}, {pos.x + radius, pos.y + radius});
    add_line({pos.x - radius, pos.y + radius}, {pos.x + radius, pos.y - radius});
}

void add_axis_aligned_bounding_box(float left, float right, float bottom, float top)
{
    add_line({left, bottom}, {right, bottom});
    add_line({right, bottom}, {right, top});
    add_line({right, top}, {left, top});
    add_line({left, top}, {left, bottom});
}

void draw()
{
    window.draw(lines);
    lines.clear();
}
} // namespace renderer