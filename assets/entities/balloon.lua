local M = {
    name = "balloon"
}

function M.build(e)
    local offset = vec2.new(-1.5, 0.0)
    local p = {}

    -- Нижний ряд (0..10 -> индексы 1..11)
    for i = 0, 10 do
        p[i + 1] = e:add_particle(vec2.new(i * 0.3 + offset.x, 0.0 + offset.y), 10.0)
    end
    -- Верхний ряд (11..21 -> индексы 12..22)
    for i = 0, 10 do
        p[12 + i] = e:add_particle(vec2.new((3.0 - i * 0.3) + offset.x, 0.3 + offset.y), 10.0)
    end

    -- Контур
    for i = 1, #p do
        local next_i = (i % #p) + 1
        e:add_distance_constraint(p[i], p[next_i], 0.0, 0.3)
    end

    -- Поперечные перемычки
    e:add_distance_constraint(p[3], p[20], 0.00001, 0.3)
    e:add_distance_constraint(p[5], p[18], 0.00001, 0.3)
    e:add_distance_constraint(p[7], p[16], 0.00001, 0.3)
    e:add_distance_constraint(p[9], p[14], 0.00001, 0.3)
    e:add_distance_constraint(p[11], p[12], 0.00001, 0.3)

    e:add_volume_constraint(p, 0.0, 1.5)
    e:add_polygon_collider(p, 0.5, 0.3, 0.0, 1, 1)

    return {
        particles = p
    }
end

return M
