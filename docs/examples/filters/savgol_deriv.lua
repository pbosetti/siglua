-- Differentiate a noisy 1 Hz sine (fs = 100 Hz): true derivative is 2*pi*cos.
local fs = 100
local sg = sig.savgol{n = 21, order = 3, deriv = 1, fs = fs}
local dv = sig.deriv{fs = fs}
local ts, truth, d_sg, d_diff = {}, {}, {}, {}  -- @hide
local e_sg, e_diff, n = 0, 0, 0
for i = 0, 3 * fs - 1 do
  local t = i / fs
  local x = math.sin(2 * math.pi * t) + 0.01 * (math.random() - 0.5) * 2
  local a, b = sg:push(x), dv:push(x)
  -- savgol 'center' output refers to the sample (n-1)/2 = 10 steps ago
  local tc = (i - 10) / fs
  local ref = 2 * math.pi * math.cos(2 * math.pi * tc)
  ts[#ts + 1], truth[#truth + 1], d_sg[#d_sg + 1], d_diff[#d_diff + 1] = tc, ref, a, b  -- @hide
  if i >= 30 then
    e_sg, e_diff, n = e_sg + (a - ref) ^ 2, e_diff + (b - 2 * math.pi * math.cos(2 * math.pi * (i - 0.5) / fs)) ^ 2, n + 1
  end
end
print("rms error savgol", math.sqrt(e_sg / n))
print("rms error deriv ", math.sqrt(e_diff / n))
local e = sig.savgol{n = 21, order = 3, deriv = 1, fs = fs, at = "end"}
print("taps (end)", #e:taps(), "newest tap", e:taps()[1])
save({t = ts, truth = truth, savgol = d_sg, deriv = d_diff}, {"t", "truth", "savgol", "deriv"})  -- @hide
