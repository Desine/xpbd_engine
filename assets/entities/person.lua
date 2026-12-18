local M = {
    name = "person"
}

function M.build(e)
    local pelvis = e:add_particle(vec2.new(0, 1.00), 29.0, "pelvis")
    local chest = e:add_particle(vec2.new(0, 1.60), 21.0, "chest")
    local head = e:add_particle(vec2.new(0, 1.85), 3.0, "head")

    local knee_l = e:add_particle(vec2.new(0, 0.50), 7.0, "knee_l")
    local knee_r = e:add_particle(vec2.new(0, 0.50), 7.0, "knee_r")
    local foot_l = e:add_particle(vec2.new(0, 0.00), 2.0, "foot_l")
    local foot_r = e:add_particle(vec2.new(0, 0.00), 2.0, "foot_r")

    local elbow_l = e:add_particle(vec2.new(0, 1.25), 1.5, "elbow_l")
    local elbow_r = e:add_particle(vec2.new(0, 1.25), 1.5, "elbow_r")
    local hand_l = e:add_particle(vec2.new(0, 0.90), 1.0, "hand_l")
    local hand_r = e:add_particle(vec2.new(0, 0.90), 1.0, "hand_r")

    -- Кости
    e:add_distance_constraint(pelvis, chest, 0.0)
    e:add_distance_constraint(chest, head, 0.0)
    e:add_distance_constraint(pelvis, knee_l, 0.0)
    e:add_distance_constraint(pelvis, knee_r, 0.0)
    e:add_distance_constraint(knee_l, foot_l, 0.0)
    e:add_distance_constraint(knee_r, foot_r, 0.0)
    e:add_distance_constraint(chest, elbow_l, 0.0)
    e:add_distance_constraint(chest, elbow_r, 0.0)
    e:add_distance_constraint(elbow_l, hand_l, 0.0)
    e:add_distance_constraint(elbow_r, hand_r, 0.0)

    -- Ограничения суставов
    e:add_angle_constraint(chest, pelvis, pelvis, knee_l, 0.0001, -30, 140)
    e:add_angle_constraint(chest, pelvis, pelvis, knee_r, 0.0001, -30, 140)
    e:add_angle_constraint(pelvis, knee_l, knee_l, foot_l, 0.0001, -150, 0)
    e:add_angle_constraint(pelvis, knee_r, knee_r, foot_r, 0.0001, -150, 0)

    e:add_angle_constraint(chest, pelvis, chest, elbow_l, 0.0001, -60, 160)
    e:add_angle_constraint(chest, pelvis, chest, elbow_r, 0.0001, -60, 160)
    e:add_angle_constraint(chest, elbow_l, elbow_l, hand_l, 0.0001, 0, 130)
    e:add_angle_constraint(chest, elbow_r, elbow_r, hand_r, 0.0001, 0, 130)

    e:add_angle_constraint(pelvis, chest, chest, head, 0.001, -10)

    -- Коллайдеры
    e:add_points_collider({
        foot_l,
        foot_r
    }, 0.8, 0.9, 0.000005, 1, 1)
    e:add_points_collider({
        pelvis,
        chest,
        head,
        knee_l,
        knee_r,
        elbow_l,
        elbow_r,
        hand_l,
        hand_r
    }, 0.3, 0.4, 0.000005, 1, 1)

    -- Сервоприводы
    e:add_angular_servo(chest, pelvis, pelvis, knee_l, 20, 1500, 20, 1500)
    e:add_angular_servo(chest, pelvis, pelvis, knee_r, 40, 1500, 20, 1500)
    e:add_angular_servo(pelvis, knee_l, knee_l, foot_l, -30, 1500, 20, 1500)
    e:add_angular_servo(pelvis, knee_r, knee_r, foot_r, -30, 1500, 20, 1500)

    e:add_angular_servo(chest, pelvis, chest, elbow_l, -30, 500, 30, 600)
    e:add_angular_servo(chest, pelvis, chest, elbow_r, -30, 500, 30, 600)
    e:add_angular_servo(chest, elbow_l, elbow_l, hand_l, 100, 500, 30, 600)
    e:add_angular_servo(chest, elbow_r, elbow_r, hand_r, 100, 500, 30, 600)

    return {
        pelvis = pelvis,
        chest = chest,
        head = head,
        knee_l = knee_l,
        knee_r = knee_r,
        foot_l = foot_l,
        foot_r = foot_r,
        elbow_l = elbow_l,
        elbow_r = elbow_r,
        hand_l = hand_l,
        hand_r = hand_r
    }
end

return M
