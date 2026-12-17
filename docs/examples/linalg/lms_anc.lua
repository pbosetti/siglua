-- Adaptive noise cancellation: a reference noise reaches the sensor through an unknown filter.
-- The LMS learns that filter; the error is the cleaned signal.
local fs = 1000
local path = {0.8, -0.4, 0.25, 0.1, -0.05, 0.02}           -- unknown to the filter
local f = sig.lms{n = 8, mu = 0.005}                      -- small mu: low misadjustment
local hist = {0, 0, 0, 0, 0, 0}
local C = {t = {}, d = {}, e = {}}                          -- @hide
local err = {0, 0}
for k = 1, 16000 do
  local ref = math.random() * 2 - 1                        -- noise measured at the source
  table.insert(hist, 1, ref); hist[7] = nil
  local noise = 0
  for i = 1, 6 do noise = noise + path[i] * hist[i] end
  local s = math.sin(2 * math.pi * 20 * k / fs)             -- wanted 20 Hz tone
  local d = s + noise                                       -- primary sensor
  local _, e = f:push(ref, d)                               -- e is the estimate of s
  if k % 8 == 0 then local j = k // 8; C.t[j], C.d[j], C.e[j] = k / fs, d, e end -- @hide
  local seg = k <= 500 and 1 or (k > 15500 and 2 or nil)
  if seg then err[seg] = err[seg] + (e - s)^2 end
end
save(C, {"t", "d", "e"})                                    -- @hide
print("rms error, first 500 samples", math.sqrt(err[1] / 500))
print("rms error, last 500 samples", math.sqrt(err[2] / 500))
print("weights", f:weights())                             -- vs path, then ~0
