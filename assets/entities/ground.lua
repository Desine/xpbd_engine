local M = {
    name = "ground"
}

---@param e Ctx
function M.build(e)
    local p = {
        e:add_particle(vec2.new(-60, -4), 0), -- 1 (0)
        e:add_particle(vec2.new(-55, -4), 0), -- 2 (1)
        e:add_particle(vec2.new(-55, 0), 0), -- 3 (2)
        e:add_particle(vec2.new(-55, 20), 0), -- 4 (3)
        e:add_particle(vec2.new(-19, -4), 0), -- 5 (4)
        e:add_particle(vec2.new(-19, 0), 0), -- 6 (5)
        e:add_particle(vec2.new(-17, -4), 0), -- 7 (6)
        e:add_particle(vec2.new(-17, 0), 0), -- 8 (7)
        e:add_particle(vec2.new(17, -4), 0), -- 9 (8)
        e:add_particle(vec2.new(17, 0), 0), -- 10 (9)
        e:add_particle(vec2.new(19, -4), 0), -- 11 (10)
        e:add_particle(vec2.new(19, 0), 0), -- 12 (11)
        e:add_particle(vec2.new(55, -4), 0), -- 13 (12)
        e:add_particle(vec2.new(55, 0), 0), -- 14 (13)
        e:add_particle(vec2.new(55, 20), 0), -- 15 (14)
        e:add_particle(vec2.new(60, -4), 0) -- 16 (15)
    }

    -- left_wall: [0, 1, 2, 3]
    e:add_polygon_collider({
        p[1],
        p[2],
        p[3],
        p[4]
    }, 0.3, 0.4, 0.0, 1, 0)
    -- floor_left: [1, 6, 7, 2]
    e:add_polygon_collider({
        p[2],
        p[7],
        p[8],
        p[3]
    }, 0.3, 0.4, 0.0, 1, 0)
    -- floor_middle: [4, 10, 11, 5]
    e:add_polygon_collider({
        p[5],
        p[11],
        p[12],
        p[6]
    }, 0.3, 0.4, 0.0, 1, 0)
    -- floor_right: [8, 12, 13, 9]
    e:add_polygon_collider({
        p[9],
        p[13],
        p[14],
        p[10]
    }, 0.3, 0.4, 0.0, 1, 0)
    -- right_wall: [12, 15, 14, 13]
    e:add_polygon_collider({
        p[13],
        p[16],
        p[15],
        p[14]
    }, 0.3, 0.4, 0.0, 1, 0)

    return {
        particles = p
    }
end

return M
