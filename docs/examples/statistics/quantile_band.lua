-- A percentile band {5%, 50%, 95%} of a noisy sine, from one object
local q = sig.quantile{n = 80, p = {0.05, 0.5, 0.95}}
local t, x, q05, q50, q95 = {}, {}, {}, {}, {} -- @hide
for i = 1, 500 do
  local v = math.sin(i / 50) + 0.3 * (math.random() - 0.5)
  local r = q:push(v)  -- r[1], r[2], r[3] for the three fractions
  t[i], x[i], q05[i], q50[i], q95[i] = i, v, r[1], r[2], r[3] -- @hide
end
save({t = t, x = x, q05 = q05, q50 = q50, q95 = q95}, {"t", "x", "q05", "q50", "q95"}) -- @hide
local r = q:get()
print("last band", r[1], r[2], r[3])
print("count", q:count())
