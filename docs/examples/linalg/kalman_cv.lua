-- Constant-velocity tracking of a 2D position with irregular timestamps.
-- State {px, py, vx, vy}; F(dt) and Q(dt) (white-noise acceleration, intensity q) per step.
local q, sr = 0.5, 0.3
local kf = sig.kalman{
  F = {{1, 0, 1, 0}, {0, 1, 0, 1}, {0, 0, 1, 0}, {0, 0, 0, 1}},
  H = {{1, 0, 0, 0}, {0, 1, 0, 0}},
  Q = {{0,0,0,0},{0,0,0,0},{0,0,0,0},{0,0,0,0}},
  R = {{sr^2, 0}, {0, sr^2}},
  x0 = {0, 0, 0, 0}, P0 = {{100,0,0,0},{0,100,0,0},{0,0,100,0},{0,0,0,100}},
}
local function model(dt)
  local a, b, c = dt^3 / 3 * q, dt^2 / 2 * q, dt * q
  return {{1, 0, dt, 0}, {0, 1, 0, dt}, {0, 0, 1, 0}, {0, 0, 0, 1}},
         {{a, 0, b, 0}, {0, a, 0, b}, {b, 0, c, 0}, {0, b, 0, c}}
end
local C = {t = {}, tx = {}, ty = {}, ex = {}, ey = {}}   -- @hide
local t, n, err = 0, 0, 0
local vx, vy = 3.0, -1.5                                  -- true velocity
for i = 1, 300 do
  local dt = 0.05 + 0.1 * math.random()                   -- 0.05 .. 0.15 s
  t = t + dt
  local F, Q = model(dt)
  kf:set{F = F, Q = Q}
  local px, py = 10 + vx * t, 5 + vy * t
  local x = kf:push({px + sr * (math.random() * 2 - 1) * 1.7, py + sr * (math.random() * 2 - 1) * 1.7})
  C.t[i], C.tx[i], C.ty[i], C.ex[i], C.ey[i] = t, px, py, x[1], x[2]   -- @hide
  if i > 100 then err = err + (x[1] - px)^2 + (x[2] - py)^2; n = n + 1 end
end
save(C, {"t", "tx", "ty", "ex", "ey"})                    -- @hide
local x = kf:state()
print("velocity estimate (truth 3, -1.5)", x[3], x[4])
print("position rms error after settling", math.sqrt(err / n))
print("velocity std from P", math.sqrt(kf:cov()[3][3]))
