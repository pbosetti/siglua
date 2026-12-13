-- Amplitude spectrum for the XY curve view: {x = frequency, y = amplitude}.
accepts = "number"

local fs = 100
local st = sig.stft{n = 256, hop = 64, window = "hann", fs = fs}

function process(x, t)
  if not st:push(x, t) then return nil end -- no new frame yet
  local s = st:get() -- the frame just completed: {f = {...}, amp = {...}}
  return {spectrum = {x = s.f, y = s.amp}}
end

local s0 = sig.time("2026-01-01T00:00:00Z") -- @hide
local n, last = 0, nil -- @hide
for i = 0, 999 do -- @hide
  local tt = i / fs -- @hide
  local out = process(2 * math.sin(2 * math.pi * 10 * tt) + math.sin(2 * math.pi * 25 * tt) + 0.2 * (math.random() - 0.5), s0 + tt) -- @hide
  if out then n, last = n + 1, out.spectrum end -- @hide
end -- @hide
print("frames", n, "bins", #last.x, "resolution Hz", last.x[2])
print("peakfreq", sig.peakfreq(last.x, last.y))
save({f = last.x, amp = last.y}, {"f", "amp"}) -- @hide
