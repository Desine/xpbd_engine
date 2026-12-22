local M = {
    name = "car_body",
    vars = {
        target_angle = 5.0,
        kp = 10000.0,
        kd = 1000.0,
        max_torque = 10000.0,
        hub_l = vec2.new(-0.3, -0.03),
        hub_r = vec2.new(1.5, -0.03)
    }
}

function M.build(e)
    local v = M.vars

    local bl = e:add_particle(vec2.new(-0.4, 0.0), 150, "bottom_l")
    local br = e:add_particle(vec2.new(1.7, 0.0), 150, "bottom_r")

    local hull = {
        bl,
        br,
        e:add_particle(vec2.new(2.1, 0.2), 150),
        e:add_particle(vec2.new(2.1, 0.6), 150),
        e:add_particle(vec2.new(1.1, 0.8), 150),
        e:add_particle(vec2.new(0.7, 1.3), 150),
        e:add_particle(vec2.new(-0.2, 1.3), 150),
        e:add_particle(vec2.new(-0.9, 0.7), 150),
        e:add_particle(vec2.new(-0.8, 0.2), 150)
    }

    local hl = e:add_particle(v.hub_l, 10, "wheel_hub_l")
    local hr = e:add_particle(v.hub_r, 10, "wheel_hub_r")

    for i = 1, #hull do
        local prev = hull[((i - 2) % #hull) + 1]
        local next = hull[(i % #hull) + 1]
        e:add_distance_constraint(hull[i], next, 0.0)
        e:add_angle_constraint(prev, hull[i], hull[i], next, 0.000001)
    end

    e:add_distance_constraint(br, hl, 0.0)
    e:add_distance_constraint(bl, hr, 0.0)  
    e:add_angle_constraint(br, bl, br, hl, 0.0, -8.0, 5.0)
    e:add_angle_constraint(bl, br, bl, hr, 0.0, -5.0, 8.0)

    local polygon_collider_id = e:add_polygon_collider(hull, 0.1, 0.3, 0.0000001, 1, 1)
    -- e:add_points_collider({
    --     hl,
    --     hr
    -- }, 0.1, 0.3, 0.0, 2, 1)

    e:add_angular_servo(br, bl, br, hl, v.target_angle, v.kp, v.kd, v.max_torque)
    e:add_angular_servo(bl, br, bl, hr, -v.target_angle, v.kp, v.kd, v.max_torque)

    return {
        bottom_l = bl,
        bottom_r = br,
        hub_l = hl,
        hub_r = hr,
        polygon_collider_id = polygon_collider_id
    }
end

return M
