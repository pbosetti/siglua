-- Fit y = a + b t to noisy data with lstsq: one row {1, t} per sample.
local A, y, ts = {}, {}, {}
for i = 1, 50 do
  local t = (i - 1) * 0.1
  A[i] = {1, t}
  ts[i] = t
  y[i] = 2.0 + 0.5 * t + 0.1 * (math.random() - 0.5) * 2
end
local c = sig.lstsq(A, y)
print("lstsq a, b", c)
print("polyfit    ", sig.polyfit(ts, y, 1))   -- same problem, ascending powers
-- minimum-norm solution of an underdetermined system x1 + x2 = 2
print("min-norm", sig.lstsq({{1, 1}}, {2}))
