-- A slow sine with three spikes: the moving mean smears them, the median ignores them
local m = sig.mstats{n = 21}
local t, raw, avg, med = {}, {}, {}, {} -- @hide
for i = 1, 400 do
  local x = math.sin(i / 40) + 0.1 * (math.random() - 0.5)
  if i == 100 or i == 220 or i == 221 or i == 330 then x = x + 4 end  -- spikes
  m:push(x)
  if i == 221 then print("at 221: mean, median, max", m:mean(), m:median(), m:max()) end
  t[i], raw[i], avg[i], med[i] = i, x, m:mean(), m:median() -- @hide
end
save({t = t, raw = raw, mean = avg, median = med}, {"t", "raw", "mean", "median"}) -- @hide

-- The window grows until it is full
local g = sig.movavg{n = 4}
for _, x in ipairs{10, 20, 30, 40, 50} do
  g:push(x)
  print(g:count(), g:mean())
end
