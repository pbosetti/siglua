-- A tone between bins (50.5 Hz, bin width 1 Hz, true amplitude 1) read through each window.
local fs, n = 1000, 1000
local x = {}
for i = 1, n do x[i] = math.sin(2 * math.pi * 50.5 * (i - 1) / fs) end
for _, k in ipairs({"rect", "hann", "flattop"}) do
  local s = sig.amp(x, fs, k)
  local _, a = sig.peakfreq(s.f, s.amp)
  print(k, "peak bin amp", math.max(s.amp[51], s.amp[52]), "far leakage at 200 Hz", s.amp[201])
end
