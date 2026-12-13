-- Simulated run of butter_drift.lua: a steady level of 1 with 20 Hz ripple and noise, with a drift ramp from t = 6 s
local s = script("butter_drift")
local fs, t0 = 100, sig.time("2026-01-01T00:00:00Z")
local C = {t = {}, raw = {}, lp = {}, p = {}, drifted = {}} -- @hide
for i = 0, 11 * fs - 1 do
  local tt = i / fs
  local x = 1 + 0.3 * math.sin(2 * math.pi * 20 * tt)
    + 0.2 * (math.random() - 0.5) + (tt > 6 and 0.8 * (tt - 6) or 0)
  local out = s.process(x, t0 + tt)
  if i % 100 == 99 then print(string.format("t=%4.1f", tt), "lp", out.lp, "p", out.p, "drifted", out.drifted) end
  if i % 5 == 0 then -- @hide
    C.t[#C.t + 1], C.raw[#C.raw + 1], C.lp[#C.lp + 1] = tt, x, out.lp -- @hide
    C.p[#C.p + 1], C.drifted[#C.drifted + 1] = out.p, out.drifted -- @hide
  end -- @hide
end
save(C, {"t", "raw", "lp", "p", "drifted"}) -- @hide
