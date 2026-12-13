-- Objects compose by passing one's output to the next: a low-passed signal,
-- its moving RMS, and a Schmitt trigger on the RMS, every 10th sample shown
local fs = 100
local lp  = sig.butter{fc = 5, fs = fs, order = 2}
local rms = sig.mstats{n = 50}
local on  = sig.schmitt{lo = 0.3, hi = 0.5, fs = fs}
local t, a, r, st = {}, {}, {}, {} -- @hide
for i = 0, 399 do
  local amp = (i >= 150 and i < 300) and 1 or 0.1   -- a burst
  local x = amp * math.sin(2 * math.pi * 2 * i / fs) + 0.05 * (math.random() - 0.5)
  rms:push(lp:push(x))
  local state = on:push(rms:rms())
  t[#t + 1], a[#a + 1], r[#r + 1], st[#st + 1] = i / fs, x, rms:rms(), state -- @hide
  if i % 50 == 49 then print(i, rms:rms(), state) end
end
save({t = t, x = a, rms = r, state = st}, {"t", "x", "rms", "state"}) -- @hide
