-- Remove 50 Hz mains hum from a slow 3 Hz signal sampled at 1 kHz.
local fs = 1000
local nf = sig.notch{f0 = 50, q = 30, fs = fs}
local rms_in, rms_out, n = 0, 0, 0
local ts, raw, out = {}, {}, {}  -- @hide
for i = 0, 2 * fs - 1 do
  local s = math.sin(2 * math.pi * 3 * i / fs)
  local x = s + 0.5 * math.sin(2 * math.pi * 50 * i / fs)
  local y = nf:push(x)
  ts[#ts + 1], raw[#raw + 1], out[#out + 1] = i / fs, x, y  -- @hide
  if i >= fs then                      -- skip the first second (ring-down)
    rms_in, rms_out, n = rms_in + (x - s) ^ 2, rms_out + (y - s) ^ 2, n + 1
  end
end
print("hum rms before", math.sqrt(rms_in / n))
print("hum rms after", math.sqrt(rms_out / n))
print("gain at 50 Hz", (nf:response(50)))
print("gain at 49 Hz", (nf:response(49)))
print("gain at 10 Hz", (nf:response(10)))
save({t = ts, raw = raw, notch = out}, {"t", "raw", "notch"})  -- @hide
