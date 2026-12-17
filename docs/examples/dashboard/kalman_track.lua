-- Run on a position field [x, y]: constant-velocity Kalman filter, dt taken from the message time t.
accepts = "array"

local q = 0.5                                   -- acceleration noise intensity
local kf = sig.kalman{
  F = {{1, 0, 1, 0}, {0, 1, 0, 1}, {0, 0, 1, 0}, {0, 0, 0, 1}},
  H = {{1, 0, 0, 0}, {0, 1, 0, 0}},
  Q = {{0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}, {0, 0, 0, 0}},
  R = {{0.09, 0}, {0, 0.09}},
  P0 = {{100, 0, 0, 0}, {0, 100, 0, 0}, {0, 0, 100, 0}, {0, 0, 0, 100}},
}
local t_prev

function process(x, t)
  local dt = t_prev and (t - t_prev) or 0       -- first sample: no time has passed
  t_prev = t
  local a, b, c = q * dt^3 / 3, q * dt^2 / 2, q * dt
  kf:set{F = {{1, 0, dt, 0}, {0, 1, 0, dt}, {0, 0, 1, 0}, {0, 0, 0, 1}},
         Q = {{a, 0, b, 0}, {0, a, 0, b}, {b, 0, c, 0}, {0, b, 0, c}}}
  local s = kf:push(x)
  return {pos = {s[1], s[2]}, vel = {s[3], s[4]}}
end

local out, t = nil, 1000 -- @hide
for i = 1, 200 do -- @hide
  t = t + 0.05 + 0.1 * math.random() -- @hide
  out = process({10 + 3 * (t - 1000) + 0.3 * (math.random() - 0.5), 5 - 1.5 * (t - 1000) + 0.3 * (math.random() - 0.5)}, t) -- @hide
end -- @hide
print("pos", out.pos)
print("vel (truth 3, -1.5)", out.vel)
