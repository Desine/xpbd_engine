local body_mod = require("car_body")

local M = {
    name = "car",
    vars = {
        rpm = 0.0,
        torque = 4000.0
    }
}

function M.build(e)
    local v = M.vars
    local body = e:spawn("car_body", vec2.new(0, 0), "body")
    local wl = e:spawn("wheel", body_mod.vars.hub_l, "wheel_l")
    local wr = e:spawn("wheel", body_mod.vars.hub_r, "wheel_r")

    e:add_distance_constraint(body.hub_l, wl.axle, 0.0)
    e:add_distance_constraint(body.hub_r, wr.axle, 0.0)

    e:add_angular_motor(body.bottom_r, body.hub_l, wl.motor_ref1, wl.motor_ref2, v.rpm, v.torque)
    e:add_angular_motor(body.bottom_l, body.hub_r, wr.motor_ref1, wr.motor_ref2, v.rpm, v.torque)

    e:ignore_collision(body.polygon_collider_id, wl.polygon_collider_id)
    e:ignore_collision(body.polygon_collider_id, wr.polygon_collider_id)
end

return M
