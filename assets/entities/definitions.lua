---@meta
---@class vec2
---@field x number
---@field y number
vec2 = {}

---@overload fun(): vec2
---@param x number
---@param y number
---@return vec2
function vec2.new(x, y)
end

---@class ParticleId
---@class EntityId
---@class DistanceConstraintId
---@class RailConstraintId
---@class AngleConstraintId
---@class VolumeConstraintId
---@class PolygonColliderId
---@class PointsColliderId
---@class AngularMotorId
---@class AngularServoId

---@class SpawnExports
---@field entity_id EntityId
---@field [string] any

---@class Ctx
---@field id EntityId
local Ctx = {}

---@param file_name string
---@param offset? vec2
---@param entity_name? string
---@return SpawnExports
function Ctx:spawn(file_name, offset, entity_name)
end

---@param pos vec2
---@param mass number
---@param name? string
---@param vel? vec2
---@return ParticleId
function Ctx:add_particle(pos, mass, name, vel)
end

---@param p1 ParticleId
---@param p2 ParticleId
---@param compliance number
---@param min_dist? number
---@param max_dist? number
---@return DistanceConstraintId
function Ctx:add_distance_constraint(p1, p2, compliance, min_dist, max_dist)
end

---@param point_id ParticleId
---@param edge1_id ParticleId
---@param edge2_id ParticleId
---@param compliance_along number
---@param compliance_perp number
---@param clamped? boolean
---@param end_offset? number
---@return RailConstraintId
function Ctx:add_rail_constraint(point_id, edge1_id, edge2_id, compliance_along, compliance_perp, clamped, end_offset)
end

---@param p1 ParticleId
---@param p2 ParticleId
---@param p3 ParticleId
---@param p4 ParticleId
---@param compliance number
---@param min_deg? number
---@param max_deg? number
---@return AngleConstraintId
function Ctx:add_angle_constraint(p1, p2, p3, p4, compliance, min_deg, max_deg)
end

---@param indices ParticleId[]
---@param compliance number
---@param rest_pressure? number
---@return VolumeConstraintId
function Ctx:add_volume_constraint(indices, compliance, rest_pressure)
end

---@param indices ParticleId[]
---@param static_friction number
---@param kinetic_friction number
---@param compliance number
---@param layer integer
---@param mask integer
---@return PolygonColliderId
function Ctx:add_polygon_collider(indices, static_friction, kinetic_friction, compliance, layer, mask)
end

---@param indices ParticleId[]
---@param static_friction number
---@param kinetic_friction number
---@param compliance number
---@param layer integer
---@param mask integer
---@return PointsColliderId
function Ctx:add_points_collider(indices, static_friction, kinetic_friction, compliance, layer, mask)
end

---@param p1 ParticleId
---@param p2 ParticleId
---@param p3 ParticleId
---@param p4 ParticleId
---@param target_rpm number
---@param max_torque number
---@return AngularMotorId
function Ctx:add_angular_motor(p1, p2, p3, p4, target_rpm, max_torque)
end

---@param p1 ParticleId
---@param p2 ParticleId
---@param p3 ParticleId
---@param p4 ParticleId
---@param target_angle_deg number
---@param kp number
---@param kd number
---@param max_torque number
---@return AngularServoId
function Ctx:add_angular_servo(p1, p2, p3, p4, target_angle_deg, kp, kd, max_torque)
end


---@overload fun(self: Ctx, points: PointsColliderId, poly: PolygonColliderId)
---@overload fun(self: Ctx, poly: PolygonColliderId, points: PointsColliderId)
---@param poly_1 PolygonColliderId
---@param poly_2 PolygonColliderId
function Ctx:ignore_collision(poly_1, poly_2)
end

