-- Scalar Kalman filter on a noisy level with a step: a random-walk model.
local kf = sig.kalman{F = 1, H = 1, Q = 1e-4, R = 0.04, x0 = 0, P0 = 1}
local C = {t = {}, z = {}, x = {}}                -- @hide
local err = 0
for i = 1, 400 do
  local truth = i <= 200 and 1.0 or 2.0
  local z = truth + 0.2 * (math.random() + math.random() + math.random() - 1.5) * 2
  local x = kf:push(z)
  C.t[i], C.z[i], C.x[i] = i, z, x                -- @hide
  if i == 100 or i == 199 or i == 220 or i == 300 or i == 400 then print(i, "z", z, "x", x) end
  if i > 300 then err = err + (x - truth)^2 end
end
save(C, {"t", "z", "x"})                           -- @hide
print("rms error, last 100", math.sqrt(err / 100), "P", kf:cov()[1][1])
