-- 2.5 Hz sine (period 0.4 s) buried in noise, fs = 50 Hz, 5 s.
local fs = 50
local x = {}
for i = 1, 250 do
  x[i] = math.sin(2 * math.pi * 2.5 * (i - 1) / fs) + 0.8 * (math.random() - 0.5) * 2
end
local ac = sig.acf(x, 60, fs) -- lags in seconds
-- first peak after lag 0: wait until r has dropped below 0, then take the first local maximum
local peak
local seen_neg = false
for k = 2, #ac.r - 1 do
  if ac.r[k] < 0 then seen_neg = true end
  if seen_neg and ac.r[k] > ac.r[k - 1] and ac.r[k] >= ac.r[k + 1] then peak = k; break end
end
print("first peak lag (s)", ac.lag[peak], "r", ac.r[peak])
print("period (s)", ac.lag[peak], "frequency (Hz)", 1 / ac.lag[peak])
save({lag = ac.lag, acf = ac.r}, {"lag", "acf"}) -- @hide
