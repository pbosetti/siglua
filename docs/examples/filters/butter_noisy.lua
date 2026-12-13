-- A 2 Hz sine buried in noise, sampled at 200 Hz, filtered by a 4th order
-- 10 Hz Butterworth lowpass. A second copy filters the clean sine alone,
-- which gives the noise left in the output.
local fs = 200
local f = sig.butter{type = "lp", order = 4, fc = 10, fs = fs}
local fc = sig.butter{type = "lp", order = 4, fc = 10, fs = fs}
local ts, clean, raw, lp = {}, {}, {}, {}
local e_in, e_out = 0, 0
for i = 0, 2 * fs - 1 do
  local c = math.sin(2 * math.pi * 2 * i / fs)
  local x = c + (math.random() - 0.5) * 2
  local y, yc = f:push(x), fc:push(c)
  ts[i + 1], clean[i + 1], raw[i + 1], lp[i + 1] = i / fs, c, x, y
  e_in, e_out = e_in + (x - c) ^ 2, e_out + (y - yc) ^ 2
end
print("noise rms in", math.sqrt(e_in / #ts), "out", math.sqrt(e_out / #ts))
save({t = ts, clean = clean, raw = raw, lp = lp}, {"t", "clean", "raw", "lp"})  -- @hide
