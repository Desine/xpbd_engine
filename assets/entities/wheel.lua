local M = {
    name = "wheel"
}

function M.build(e)
    local axle = e:add_particle(vec2.new(0, 0), 5.0, "axle")
    local r, n, rim = 0.4, 12, {}

    for i = 0, n - 1 do
        local a = (i / n) * 2 * math.pi
        rim[i + 1] = e:add_particle(vec2.new(r * math.cos(a), r * math.sin(a)), 1.0)
    end

    for i = 1, n do
        local next_i = (i % n) + 1
        e:add_distance_constraint(axle, rim[i], 0.00001)
        e:add_distance_constraint(rim[i], rim[next_i], 0.0)
    end

    for i = 1, 11, 2 do
        e:add_angle_constraint(rim[i], axle, axle, rim[(i + 1) % n + 1], 0.000005)
    end

    local polygon_collider_id = e:add_polygon_collider(rim, 0.6, 0.8, 0.000005, 1, 1)

    return {
        axle = axle,
        motor_ref1 = rim[1],
        motor_ref2 = rim[7],
        polygon_collider_id = polygon_collider_id
    }
end

return M
