-- Simulated run of vibration.lua: 3-axis accelerometer at 100 Hz, 12 Hz tone on z, plus a 1.5 g offset (shock, tilt) from t = 6 s
local s = script("vibration")
local seen
local fs, t0 = 100, sig.time("2026-01-01T00:00:00Z")
local C = {t = {}, norm = {}, rms = {}, alarm = {}, peak_f = {}} -- @hide
for i = 0, 10 * fs - 1 do
  local tt = i / fs
  local z = 1 + (tt < 6 and 0 or 1.5) + 0.2 * math.sin(2 * math.pi * 12 * tt) -- gravity + shock + vibration
  local x = {0.05 * (math.random() - 0.5), 0.05 * (math.random() - 0.5), z}
  local out = s.process(x, t0 + tt)
  if out.alarm ~= 0 and not seen then seen = true; print(string.format("t=%4.2f", tt), "first alarm", out.alarm) end
  if i % 100 == 99 then
    print(string.format("t=%4.1f", tt), "norm", out.norm, "rms", out.rms, "alarm", out.alarm, "peak_f", out.peak_f)
  end
  C.t[#C.t + 1], C.norm[#C.norm + 1], C.rms[#C.rms + 1] = tt, out.norm, out.rms -- @hide
  C.alarm[#C.alarm + 1], C.peak_f[#C.peak_f + 1] = out.alarm, out.peak_f -- @hide
end
save(C, {"t", "norm", "rms", "alarm", "peak_f"}) -- @hide
