-- Fit a noisy quadratic, evaluate it, and find the apex.
local t, y = {}, {}
for i = 1, 60 do
  t[i] = i * 0.05
  y[i] = 1 - 2 * t[i] + 0.8 * t[i]^2 + 0.05 * (math.random() - 0.5) * 2
end
local c = sig.polyfit(t, y, 2)               -- ascending powers: c0, c1, c2
print("coefficients (truth 1, -2, 0.8)", c)
print("fit at t=1.5", sig.polyval(c, 1.5), "truth", 1 - 3 + 0.8 * 2.25)
print("apex t", -c[2] / (2 * c[3]))
local r = sig.polyval(c, t)                  -- an array in, an array out
local sse = 0
for i = 1, #t do sse = sse + (y[i] - r[i])^2 end
print("rms residual", math.sqrt(sse / #t))
