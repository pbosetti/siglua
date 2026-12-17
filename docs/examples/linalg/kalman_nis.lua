-- NIS (normalised innovation squared) is chi-square with m dof when the model is right: mean m.
local function run(R_model)
  local kf = sig.kalman{F = 1, H = 1, Q = 1e-3, R = R_model, x0 = 0, P0 = 1}
  local sum, n, level = 0, 0, 0
  for i = 1, 2000 do
    level = level + 0.03 * (math.random() - 0.5) * 2    -- true random walk, variance 3e-4
    kf:push(level + 0.5 * (math.random() * 2 - 1) * 1.732)  -- noise variance 0.25
    if i > 100 then sum = sum + kf:nis(); n = n + 1 end
  end
  return sum / n
end
print("R = 0.25 (right), mean NIS", run(0.25))
print("R = 0.025 (too small), mean NIS", run(0.025))
print("R = 2.5 (too large), mean NIS", run(2.5))
local kf = sig.kalman{F = 1, H = 1, Q = 1, R = 1}
print("before the first update", kf:nis(), kf:innovation())
