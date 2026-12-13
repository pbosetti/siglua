-- Vibration monitor for a 3-axis array such as accel [ax, ay, az]. Run it on
-- the array field. Plot norm and rms in a Time series, peak_f in a Time series
-- (it appears once the first 256-sample segment is complete), alarm as steps.
accepts = "array"

local fs = 100 -- sample rate of the field, Hz
local ms = sig.mstats{n = 100}
local wl = sig.welch{n = 256, fs = fs}
local cs = sig.cusum{k = 0.5, h = 5}

function process(x, t)
  local n = sig.norm(x)
  ms:push(n)
  local out = {norm = n, rms = ms:rms(), alarm = cs:push(n)}
  wl:push(n - ms:mean()) -- without DC, whose leakage would mask the peak
  local w = wl:get() -- latest average, nil until the first segment
  if w then out.peak_f = sig.peakfreq(w.f, w.psd) end
  return out
end
