-- Simulated run of events.lua: a 2 Hz sine of amplitude 1 with noise, sampled at 100 Hz
local s = script("events")
local t0 = sig.time("2026-01-01T00:00:00Z")
local C = {t = {}, x = {}, freq = {}, peak = {}, state = {}} -- @hide
for i = 0, 5 * 100 - 1 do
  local tt = i / 100
  local x = math.sin(2 * math.pi * 2 * tt) + 0.05 * (math.random() - 0.5)
  local out = s.process(x, t0 + tt)
  if out.peak ~= 0 then print(string.format("t=%.2f", tt), "peak", out.peak, "freq", out.freq, "state", out.state) end
  C.t[#C.t + 1], C.x[#C.x + 1], C.freq[#C.freq + 1] = tt, x, out.freq -- @hide
  C.peak[#C.peak + 1], C.state[#C.state + 1] = out.peak, out.state -- @hide
end
save(C, {"t", "x", "freq", "peak", "state"}) -- @hide
