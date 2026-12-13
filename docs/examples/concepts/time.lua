-- Without t, the sample clock advances by 1/fs from 0
local d = sig.deriv{fs = 10}
d:push(0); print(d:push(1))       -- (1 - 0) / 0.1 s

-- With t, the real intervals are used: numbers (s) or ISO 8601 strings
local d2 = sig.deriv()
d2:push(0, "2026-01-01T12:00:00Z")
print(d2:push(1, "2026-01-01T12:00:00.250Z"))   -- (1 - 0) / 0.25 s
print(sig.time("2026-01-01T13:00:00+01:00") == sig.time("2026-01-01T12:00:00Z"))

-- An irregular stream: the first-order low-pass weighs each step by its dt
local lp = sig.lowpass{fc = 1}
local t, x, y = {}, {}, {} -- @hide
local now = 0
for i = 1, 200 do
  now = now + 0.01 + 0.04 * math.random()        -- 10..50 ms between samples
  local v = (now > 1 and 1 or 0) + 0.05 * (math.random() - 0.5)
  local out = lp:push(v, now)
  t[i], x[i], y[i] = now, v, out -- @hide
end
print(string.format("after %.2f s: %.4f", now, lp:push(1, now + 0.01)))
save({t = t, raw = x, lp = y}, {"t", "raw", "lp"}) -- @hide
