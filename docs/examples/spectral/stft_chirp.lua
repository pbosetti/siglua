-- Spectrogram of a 100 -> 300 Hz sweep: 256-point frames every 128 samples at 1 kHz.
local fs = 1000
local st = sig.stft{n = 256, hop = 128, window = "hann", fs = fs}
local frames, t = 0, 0
local rows = {} -- @hide
for i = 1, 4000 do
  local f = 100 + 200 * i / 4000        -- instantaneous frequency
  t = t + f / fs
  local r = st:push(math.sin(2 * math.pi * t))
  if r then                              -- nil until a frame completes
    frames = frames + 1
    local pf = sig.peakfreq(r.f, r.amp)
    if frames % 6 == 1 then print("frame", frames, "peak Hz", pf) end
  end
end
print("frames", frames, "resolution Hz", fs / 256)
-- vector input: one amp array per channel
local v = sig.stft{n = 8, fs = 8}
local out
for i = 1, 8 do out = v:push({math.sin(2 * math.pi * (i - 1) / 8), 1}) end
print("channels", #out.amp, "bins", #out.amp[1])
