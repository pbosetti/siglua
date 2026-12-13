-- Simulated run of waterfall.lua: a chirp whose frequency rises from 0.02 to 0.3 cycles/sample
local s = script("waterfall")
local t0, N = sig.time("2026-01-01T00:00:00Z"), 2000
local emitted, last, phase = 0, nil, 0
for i = 0, N - 1 do
  phase = phase + 2 * math.pi * (0.02 + 0.28 * i / N)
  local out = s.process(math.sin(phase) + 0.05 * (math.random() - 0.5), t0 + i / 100)
  if out then emitted, last = emitted + 1, out.waterfall end
end
print("messages", emitted, "of", N, "samples")
print("rows", #last, "bins per row", #last[1])
print("last row, first bins (dB)", last[#last])
local f, db = {}, {} -- @hide
for k = 1, #last[1] do f[k] = (k - 1) / 128; db[k] = last[#last][k] end -- @hide
save({f = f, db = db}, {"f", "db"}) -- @hide
