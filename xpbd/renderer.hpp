#pragma once
#include <SFML/Graphics.hpp>
#include "glm/glm.hpp"
#include <vector>

namespace renderer
{
    extern int width;
    extern int height;
    extern float scale;

    extern sf::RenderWindow window;
    extern sf::View view;

    void set_color(sf::Color color);
    void add_line(const glm::vec2 &from, const glm::vec2 &to);
    void add_segmented_line(const std::vector<glm::vec2> &points);
    void add_segmented_loop(const std::vector<glm::vec2> &points);
    void add_circle(const glm::vec2 &pos, float radius);
    void add_axis_aligned_bounding_box(float left, float right, float bottom, float top);
    void draw();

    void setup_window();
    void setup_view();
    void zoom(float factor);
    void resize(float width, float height);
    bool setup_imgui();
};
