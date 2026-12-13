-- 123.4 Hz at 1 kHz with a 1000-point frame: bins are 1 Hz apart, the tone sits between 123 and 124.
local fs, n = 1000, 1000
local x = {}
for i = 1, n do x[i] = 2 * math.sin(2 * math.pi * 123.4 * (i - 1) / fs) end
local s = sig.amp(x, fs, "hann")
local kmax = 1
for k = 2, #s.amp do if s.amp[k] > s.amp[kmax] then kmax = k end end
print("max bin", s.f[kmax])
print("interpolated", sig.peakfreq(s.f, s.amp))   -- frequency, amplitude
-- DC is skipped; a max bin next to a larger DC bin is not a local maximum, so no interpolation
print("DC dominates", sig.peakfreq({0, 1, 2, 3}, {9, 5, 1, 1}))
