-- Running 95th percentile of a noisy signal with outliers, against mean + 2 std
local q = sig.quantile{n = 100, p = 0.95}
local m = sig.mstats{n = 100}
local t, x, q95, band = {}, {}, {}, {} -- @hide
for i = 1, 600 do
  local v = math.sin(i / 60) + 0.2 * (math.random() - 0.5)
  if i % 50 == 0 then v = v + 3 end  -- an outlier every 50 samples
  q:push(v)
  m:push(v)
  t[i], x[i], q95[i], band[i] = i, v, q:get(), m:mean() + 2 * m:std() -- @hide
  if i == 599 or i == 600 then print(i, q:get(), m:mean() + 2 * m:std()) end
end
save({t = t, x = x, q95 = q95, mean2std = band}, {"t", "x", "q95", "mean2std"}) -- @hide

-- The window grows until it is full
local g = sig.quantile{n = 4, p = 0.5}
for _, v in ipairs{10, 20, 30, 40, 50} do
  g:push(v)
  print(g:count(), g:get())
end
