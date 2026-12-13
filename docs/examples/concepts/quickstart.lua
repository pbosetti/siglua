-- A noisy 1 Hz sine sampled at 100 Hz: low-pass it and track statistics
local fs = 100
local lp = sig.butter{type = "lp", order = 4, fc = 5, fs = fs}
local st = sig.stats()
local t, r, f = {}, {}, {} -- @hide
for i = 0, 299 do
  local x = math.sin(2 * math.pi * i / fs) + 0.3 * (math.random() - 0.5)
  local y = lp:push(x)
  st:push(x - y)                      -- what the filter removed
  t[#t + 1], r[#r + 1], f[#f + 1] = i / fs, x, y -- @hide
end
print("removed noise: mean", st:mean(), "std", st:std())
save({t = t, raw = r, filtered = f}, {"t", "raw", "filtered"}) -- @hide
