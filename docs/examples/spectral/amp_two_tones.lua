-- 50 Hz (A=1) + 120 Hz (A=0.5) + noise, 1 s at 1 kHz: bins are 1 Hz apart.
local fs, n = 1000, 1000
local x = {}
for i = 1, n do
  local t = (i - 1) / fs
  x[i] = math.sin(2 * math.pi * 50 * t) + 0.5 * math.sin(2 * math.pi * 120 * t)
         + 0.1 * (math.random() - 0.5)
end
local s = sig.amp(x, fs)                -- rectangular window: both tones sit on a bin
print("bins", #s.f, "df", s.f[2] - s.f[1])
print("A(50 Hz)", s.amp[51])             -- bin k <-> index k+1
print("A(120 Hz)", s.amp[121])
save({f = s.f, amp = s.amp}, {"f", "amp"}) -- @hide
